"""Sequence records and shared coordinate conventions."""

from dataclasses import dataclass

from .sequence import Sequence


@dataclass(frozen=True, slots=True)
class Span:
    """Zero-based half-open interval on an original, forward sequence."""

    start: int
    end: int

    def __post_init__(self) -> None:
        if self.start < 0 or self.end < self.start:
            raise ValueError("expected 0 <= start <= end")

    def __len__(self) -> int:
        return self.end - self.start


@dataclass(frozen=True, slots=True)
class Feature:
    """Preserve a GenBank feature location expression without flattening it.

    Locations may be compound, fuzzy or remote. A structured location model
    belongs to the parser implementation milestone.
    """

    kind: str
    location: str
    qualifiers: tuple[tuple[str, str | None], ...] = ()


@dataclass(frozen=True, slots=True)
class SequenceRecord:
    identifier: str
    sequence: Sequence
    description: str = ""
    annotations: tuple[tuple[str, str], ...] = ()
    features: tuple[Feature, ...] = ()
