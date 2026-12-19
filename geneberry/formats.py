"""Text record I/O contracts, independent of compute backends."""

from enum import Enum
from typing import Iterable, Iterator, Protocol, TextIO

from .record import SequenceRecord


class RecordFormat(str, Enum):
    FASTA = "fasta"
    GENBANK = "genbank"


class RecordReader(Protocol):
    format: RecordFormat

    def read(self, stream: TextIO) -> Iterator[SequenceRecord]:
        """Yield records in source order without closing the caller's stream."""
        ...


class RecordWriter(Protocol):
    format: RecordFormat

    def write(self, records: Iterable[SequenceRecord], stream: TextIO) -> int:
        """Write records, return their count, and leave the stream open."""
        ...
