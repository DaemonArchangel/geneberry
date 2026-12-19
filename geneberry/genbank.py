"""Streaming reader for conventional, sequence-bearing GenBank flatfiles.

Locations remain GenBank expressions; no remote sequence fetching, feature
resolution, or lossless flatfile round trip is attempted.
"""

from typing import ClassVar, Iterator, TextIO

from .formats import ParseError, RecordFormat
from .record import Feature, SequenceRecord
from .sequence import Alphabet, Sequence


def _error(line: int, message: str) -> ParseError:
    return ParseError(RecordFormat.GENBANK, line, message)


class _FeatureBuilder:
    def __init__(self, kind: str, location: str, line: int) -> None:
        self.kind = kind
        self.line = line
        self.location = [location]
        self.qualifiers: list[tuple[str, str | None]] = []
        self.key: str | None = None
        self.parts: list[str] = []
        self.quoted = False
        self.in_quote = False

    def _finish_qualifier(self, line: int) -> None:
        if self.in_quote:
            raise _error(line, "unterminated quoted feature qualifier")
        if self.key is not None:
            if self.key == "translation":
                value = "".join("".join(self.parts).split())
            else:
                value = " ".join(self.parts)
            self.qualifiers.append((self.key, value))
        self.key = None
        self.parts = []
        self.quoted = False

    def _quoted_chunk(self, text: str, line: int) -> None:
        # INSDC text qualifiers escape a literal double quote by doubling it.
        chunk: list[str] = []
        i = 0
        while i < len(text):
            if text[i] != '"':
                chunk.append(text[i])
                i += 1
            elif i + 1 < len(text) and text[i + 1] == '"':
                chunk.append('"')
                i += 2
            else:
                if text[i + 1:].strip():
                    raise _error(line, "unexpected text after closing qualifier quote")
                self.in_quote = False
                break
        self.parts.append("".join(chunk))

    def feed(self, payload: str, line: int) -> None:
        if self.in_quote:
            self._quoted_chunk(payload, line)
            return
        if payload.startswith("/"):
            self._finish_qualifier(line)
            key, separator, value = payload[1:].partition("=")
            if not key or any(c.isspace() for c in key):
                raise _error(line, "invalid feature qualifier name")
            if not separator:
                self.qualifiers.append((key, None))
                return
            self.key = key
            if value.startswith('"'):
                self.quoted = self.in_quote = True
                self._quoted_chunk(value[1:], line)
            else:
                self.parts.append(value)
        elif self.key is not None and not self.quoted:
            self.parts.append(payload)
        elif self.key is None and not self.qualifiers:
            self.location.append(payload)
        else:
            raise _error(line, "unexpected feature continuation")

    def finish(self, line: int) -> Feature:
        self._finish_qualifier(line)
        location = "".join("".join(self.location).split())
        if not location:
            raise _error(self.line, "feature has no location")
        return Feature(self.kind, location, tuple(self.qualifiers))


class _RecordBuilder:
    def __init__(self, locus: str, line: int) -> None:
        fields = locus.split()
        if len(fields) < 3 or fields[2].lower() not in ("bp", "aa"):
            raise _error(line, "unsupported LOCUS layout (expected name, length, bp/aa)")
        self.name = fields[0]
        try:
            self.length = int(fields[1])
        except ValueError as exc:
            raise _error(line, "invalid LOCUS sequence length") from exc
        if self.length < 0:
            raise _error(line, "negative LOCUS sequence length")
        self.unit = fields[2].lower()
        self.line = line
        self.section = "header"
        self.seen_origin = False
        self.seen_features = False
        self.fields: list[tuple[str, list[str]]] = [("LOCUS", [locus])]
        self.features: list[Feature] = []
        self.feature: _FeatureBuilder | None = None
        self.data = bytearray()

    def _finish_feature(self, line: int) -> None:
        if self.feature is not None:
            self.features.append(self.feature.finish(line))
            self.feature = None

    def feed(self, text: str, line: int) -> None:
        if not text.strip():
            return

        if self.section == "origin":
            fields = text.split()
            if not fields[0].isdigit() or len(fields) < 2:
                raise _error(line, "expected numbered ORIGIN sequence line")
            if int(fields[0]) != len(self.data) + 1:
                raise _error(line, "ORIGIN sequence position is inconsistent")
            try:
                self.data.extend("".join(fields[1:]).encode("ascii"))
            except UnicodeEncodeError as exc:
                raise _error(line, "non-ASCII sequence") from exc
            if len(self.data) > self.length:
                raise _error(line, "ORIGIN exceeds declared LOCUS length")
            return

        if text.startswith("FEATURES") and text[:12].strip() == "FEATURES":
            if self.seen_features:
                raise _error(line, "duplicate FEATURES section")
            self.section = "features"
            self.seen_features = True
            return

        if text.startswith("ORIGIN") and text[:12].strip() == "ORIGIN":
            self._finish_feature(line)
            self.section = "origin"
            self.seen_origin = True
            return

        if self.section == "features":
            if text.startswith("     "):
                kind = text[5:21].strip()
                payload = text[21:].strip()
                if kind:
                    self._finish_feature(line)
                    self.feature = _FeatureBuilder(kind, payload, line)
                elif self.feature is not None:
                    self.feature.feed(payload, line)
                else:
                    raise _error(line, "feature continuation before feature key")
                return
            # Optional top-level fields can follow FEATURES.
            self._finish_feature(line)
            self.section = "header"

        key = text[:12].strip()
        value = text[12:].strip()
        if key:
            self.fields.append((key, [value]))
        elif self.fields:
            self.fields[-1][1].append(value)
        else:
            raise _error(line, "header continuation before field")

    def finish(self, line: int) -> SequenceRecord:
        self._finish_feature(line)
        if not self.seen_origin:
            raise _error(line, "record has no ORIGIN sequence (assembly-only records unsupported)")
        if len(self.data) != self.length:
            raise _error(line, "ORIGIN length does not match LOCUS")
        raw = bytes(self.data).upper()
        # GenBank can represent RNA molecules using the DNA alphabet.
        # Keep molecule metadata untouched; classify by the actual encoding.
        alphabet = Alphabet.PROTEIN if self.unit == "aa" else (
            Alphabet.RNA if b"U" in raw else Alphabet.DNA
        )
        try:
            sequence = Sequence(raw, alphabet)
        except ValueError as exc:
            raise _error(line, str(exc)) from exc

        metadata = tuple((key, " ".join(parts)) for key, parts in self.fields)

        def first(key: str) -> str:
            return next((value for name, value in metadata if name == key), "")

        accession = first("VERSION").split() or first("ACCESSION").split() or [self.name]
        return SequenceRecord(
            accession[0],
            sequence,
            first("DEFINITION"),
            metadata,
            tuple(self.features),
        )


class GenBankReader:
    format: ClassVar[RecordFormat] = RecordFormat.GENBANK

    def read(self, stream: TextIO) -> Iterator[SequenceRecord]:
        builder: _RecordBuilder | None = None
        number = 0
        for number, raw in enumerate(stream, 1):
            text = raw.rstrip("\r\n")
            if text[:12].strip() == "LOCUS" and not text.startswith(" "):
                if builder is not None:
                    raise _error(number, "new LOCUS before previous record terminator")
                builder = _RecordBuilder(text[12:].strip(), number)
            elif text.strip() == "//":
                if builder is None:
                    raise _error(number, "terminator before LOCUS")
                yield builder.finish(number)
                builder = None
            elif builder is not None:
                builder.feed(text, number)
            elif text.strip():
                raise _error(number, "expected LOCUS")
        if builder is not None:
            raise _error(number, "unterminated record (missing //)")


def read_genbank(stream: TextIO) -> Iterator[SequenceRecord]:
    return GenBankReader().read(stream)
