"""Portable reference CPU implementation using Python's standard library."""

from dataclasses import dataclass
from typing import ClassVar

from ..alignment import AlignmentOptions, AlignmentResult
from ..backend import Device
from ..sequence import Sequence
from ..translation import ORF, ORFOptions, TranslationOptions
from . import _nucleotide, _pairwise


@dataclass(frozen=True, slots=True)
class ReferenceBackend:
    """Readable scalar baseline, not a production-scale aligner.

    The cell limit bounds traceback allocation. Score-only alignments allocate
    rolling score rows, regardless of the size of the alignment matrix.
    """

    traceback_cell_limit: int | None = 10_000_000
    name: ClassVar[str] = "reference"
    device: ClassVar[Device] = Device("cpu")

    def __post_init__(self) -> None:
        if self.traceback_cell_limit is not None and self.traceback_cell_limit <= 0:
            raise ValueError("traceback cell limit must be positive or None")

    def translate(
        self, sequence: Sequence, options: TranslationOptions = TranslationOptions()
    ) -> Sequence:
        return _nucleotide.translate(sequence, options)

    def find_orfs(
        self, sequence: Sequence, options: ORFOptions = ORFOptions()
    ) -> tuple[ORF, ...]:
        return _nucleotide.find_orfs(sequence, options)

    def align(
        self, query: Sequence, target: Sequence, options: AlignmentOptions = AlignmentOptions()
    ) -> AlignmentResult:
        return _pairwise.align(query, target, options, self.traceback_cell_limit)
