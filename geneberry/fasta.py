"""Streaming, ungapped FASTA I/O."""

from dataclasses import dataclass
from typing import ClassVar, Iterable, Iterator, TextIO

from .formats import ParseError, RecordFormat
from .record import SequenceRecord
from .sequence import Alphabet, Sequence


@dataclass(frozen=True, slots=True)
class FastaReader:
    """One record at a time; the alphabet is explicitly caller-selected."""

    alphabet: Alphabet = Alphabet.UNKNOWN
    format: ClassVar[RecordFormat] = RecordFormat.FASTA

    def read(self, stream: TextIO) -> Iterator[SequenceRecord]:
        identifier: str | None = None
        description = ""
        start_line = 0
        data = bytearray()

        def record() -> SequenceRecord:
            assert identifier is not None
            try:
                sequence = Sequence(bytes(data), self.alphabet)
            except ValueError as exc:
                raise ParseError(self.format, start_line, str(exc)) from exc
            return SequenceRecord(identifier, sequence, description)

        for number, line in enumerate(stream, 1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue

            if line.startswith(">"):
                fields = line[1:].split(maxsplit=1)
                if not fields:
                    raise ParseError(self.format, number, "missing identifier")
                if identifier is not None:
                    yield record()
                    data.clear()
                identifier = fields[0]
                description = fields[1] if len(fields) > 1 else ""
                start_line = number
            else:
                if identifier is None:
                    raise ParseError(self.format, number, "sequence before header")
                try:
                    data.extend("".join(line.split()).encode("ascii"))
                except UnicodeEncodeError as exc:
                    raise ParseError(self.format, number, "non-ASCII sequence") from exc

        if identifier is not None:
            yield record()


@dataclass(frozen=True, slots=True)
class FastaWriter:
    """Write identifiers, descriptions and sequences, not record annotations."""

    width: int = 80
    format: ClassVar[RecordFormat] = RecordFormat.FASTA

    def __post_init__(self) -> None:
        if self.width <= 0:
            raise ValueError("FASTA line width must be positive")

    def write(self, records: Iterable[SequenceRecord], stream: TextIO) -> int:
        count = 0
        for record in records:
            identifier = record.identifier
            description = record.description
            if not identifier or any(c.isspace() for c in identifier):
                raise ValueError("FASTA identifier must be a nonempty token")
            if "\n" in description or "\r" in description:
                raise ValueError("FASTA description must be a single line")
            header = identifier + (" " + description if description else "")
            stream.write(">" + header + "\n")
            data = record.sequence.data
            for i in range(0, len(data), self.width):
                stream.write(data[i:i + self.width].decode("ascii") + "\n")
            count += 1
        return count


def read_fasta(
    stream: TextIO, alphabet: Alphabet = Alphabet.UNKNOWN
) -> Iterator[SequenceRecord]:
    return FastaReader(alphabet).read(stream)
