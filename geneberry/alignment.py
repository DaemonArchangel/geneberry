"""Backend-neutral pairwise alignment contracts."""

from dataclasses import dataclass
from enum import Enum

from .matrix import SubstitutionMatrix
from .record import Span


class AlignmentMode(str, Enum):
    GLOBAL = "global"
    LOCAL = "local"


@dataclass(frozen=True, slots=True)
class AlignmentOptions:
    """Integer substitution scores and nonnegative affine gap penalties.

    A gap of length k costs gap_open + (k - 1) * gap_extend.
    A matrix overrides match and mismatch. Adjacent opposing gaps are allowed.
    """

    mode: AlignmentMode = AlignmentMode.GLOBAL
    match: int = 2
    mismatch: int = -1
    gap_open: int = 3
    gap_extend: int = 1
    traceback: bool = True
    matrix: SubstitutionMatrix | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.mode, AlignmentMode):
            raise TypeError("mode must be an AlignmentMode")
        if any(type(score) is not int for score in (
            self.match, self.mismatch, self.gap_open, self.gap_extend
        )):
            raise TypeError("alignment scores and penalties must be integers")
        if self.gap_open < 0 or self.gap_extend < 0:
            raise ValueError("gap penalties must be nonnegative")


class EditKind(str, Enum):
    MATCH = "="
    MISMATCH = "X"
    INSERTION = "I"  # consumes query, not target
    DELETION = "D"   # consumes target, not query


@dataclass(frozen=True, slots=True)
class Edit:
    kind: EditKind
    length: int

    def __post_init__(self) -> None:
        if self.length <= 0:
            raise ValueError("edit length must be positive")


@dataclass(frozen=True, slots=True)
class Alignment:
    """Traceback for an alignment, relative to the original input sequences."""

    query_span: Span
    target_span: Span
    edits: tuple[Edit, ...]


@dataclass(frozen=True, slots=True)
class AlignmentResult:
    """A score is always available; the path is optional for score-only work."""

    score: int
    alignment: Alignment | None = None
