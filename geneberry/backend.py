"""Execution contract shared by reference and accelerated implementations."""

from dataclasses import dataclass
from typing import Iterator, Protocol, runtime_checkable

from .batch import SequenceBatch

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

    @property
    def name(self) -> str: ...

    @property
    def device(self) -> Device: ...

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


@runtime_checkable
class BatchBackend(Protocol):
    def align_batch(
        self, queries: SequenceBatch, targets: SequenceBatch, options: AlignmentOptions
    ) -> Iterator[AlignmentResult]: ...


def select_backend(name: str = "auto", *, available: tuple[ComputeBackend, ...] = ()) -> ComputeBackend:
    """Use caller priority for auto selection. Never silently replace an explicit request."""
    from .backends.reference import ReferenceBackend

    for backend in available:
        if name == "auto" or backend.name == name:
            return backend
    if name in ("auto", "reference"):
        return ReferenceBackend()
    raise LookupError(f"backend unavailable: {name}")


def align_batch(
    queries: SequenceBatch, targets: SequenceBatch,
    options: AlignmentOptions = AlignmentOptions(traceback=False),
    *, backend: ComputeBackend | None = None,
) -> Iterator[AlignmentResult]:
    """Use a batch kernel where available, otherwise adapt the scalar API."""
    if len(queries) != len(targets):
        raise ValueError("paired batches must have equal record counts")
    engine = select_backend() if backend is None else backend
    if isinstance(engine, BatchBackend):
        yield from engine.align_batch(queries, targets, options)
        return
    for q, t in zip(queries, targets):
        yield engine.align(Sequence(bytes(q.data), q.alphabet),
                           Sequence(bytes(t.data), t.alphabet), options)
