"""Translation and open reading frame request/result types."""

from dataclasses import dataclass
from enum import IntEnum

from .record import Span


class Strand(IntEnum):
    FORWARD = 1
    REVERSE = -1


@dataclass(frozen=True, slots=True)
class TranslationOptions:
    """Translate a DNA/RNA sequence from a zero-based frame offset.

    table is the NCBI genetic code table identifier. The reference
    backend supports tables 1, 2 and 11. Definite ambiguous codons translate normally;
    mixed interpretations use X, and stops use *. By default, an incomplete
    trailing codon is an error.
    """

    table: int = 1
    frame: int = 0
    allow_partial: bool = False

    def __post_init__(self) -> None:
        if self.table < 1:
            raise ValueError("genetic code table must be positive")
        if self.frame not in (0, 1, 2):
            raise ValueError("frame must be 0, 1 or 2")


@dataclass(frozen=True, slots=True)
class ORFOptions:
    table: int = 1
    strands: tuple[Strand, ...] = (Strand.FORWARD, Strand.REVERSE)
    min_length_nt: int = 0
    include_partial: bool = False
    alternative_starts: bool = False

    def __post_init__(self) -> None:
        if self.table < 1 or self.min_length_nt < 0:
            raise ValueError("invalid genetic code table or minimum length")
        if not self.strands or any(not isinstance(s, Strand) for s in self.strands):
            raise ValueError("at least one valid strand is required")
        if len(set(self.strands)) != len(self.strands):
            raise ValueError("strands must not contain duplicates")


@dataclass(frozen=True, slots=True)
class ORF:
    """Coordinates on the input sequence, irrespective of reading direction.

    A present terminal stop codon is included in span and min_length_nt.
    frame is relative to the beginning of the oriented input sequence.
    """

    span: Span
    strand: Strand
    frame: int
    has_start: bool
    has_stop: bool
