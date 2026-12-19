"""Execution contract shared by reference and accelerated implementations."""

from dataclasses import dataclass
from typing import Protocol

from .alignment import AlignmentOptions, AlignmentResult
from .sequence import Sequence
from .translation import ORF, ORFOptions, TranslationOptions


@dataclass(frozen=True, slots=True)
class Device:
    """Logical execution location, not an assertion of hardware availability."""

    kind: str
    index: int = 0

    def __post_init__(self) -> None:
        if not self.kind or self.index < 0:
            raise ValueError("invalid device")


class ComputeBackend(Protocol):
    """A synchronous semantic interface; execution strategy is backend-owned.

    Parsing and serialization are intentionally outside this interface.
    The reference CPU backend defines the initial scalar behavior.
    """

    name: str
    device: Device

    def translate(self, sequence: Sequence, options: TranslationOptions) -> Sequence:
        """Return a protein sequence for a DNA or RNA input."""
        ...

    def find_orfs(self, sequence: Sequence, options: ORFOptions) -> tuple[ORF, ...]:
        """Return ORF locations relative to the original nucleotide sequence."""
        ...

    def align(
        self, query: Sequence, target: Sequence, options: AlignmentOptions
    ) -> AlignmentResult:
        """Compute a pairwise alignment score and optional traceback."""
        ...
