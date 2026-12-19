"""Portable reference CPU implementation using Python's standard library."""

from dataclasses import dataclass
from typing import ClassVar, Iterator

from ..batch import SequenceBatch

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

    def align_batch(
        self, queries: SequenceBatch, targets: SequenceBatch,
        options: AlignmentOptions = AlignmentOptions(traceback=False),
    ) -> Iterator[AlignmentResult]:
        """Align paired entries in order, releasing DP storage between pairs."""
        if len(queries) != len(targets):
            raise ValueError("paired batches must have equal record counts")
        for query, target in zip(queries, targets):
            yield _pairwise.align(query, target, options, self.traceback_cell_limit)
