"""Integer substitution matrices with query rows and target columns."""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class SubstitutionMatrix:
    symbols: bytes
    rows: tuple[tuple[int, ...], ...]

    def __post_init__(self) -> None:
        n = len(self.symbols)
        if not isinstance(self.symbols, bytes) or not n or len(set(self.symbols)) != n:
            raise ValueError("expected distinct byte symbols")
        rows = tuple(tuple(row) for row in self.rows)
        if len(rows) != n or any(len(row) != n for row in rows):
            raise ValueError("substitution matrix must be square and match its alphabet")
        if any(type(x) is not int for row in rows for x in row):
            raise TypeError("integer substitution scores required")
        object.__setattr__(self, "rows", rows)

    @classmethod
    def from_biopython(cls, name: str = "BLOSUM62") -> "SubstitutionMatrix":
        """Import a named integer-valued matrix only when explicitly requested."""
        from Bio.Align import substitution_matrices

        matrix = substitution_matrices.load(name)
        if matrix.ndim != 2 or not isinstance(matrix.alphabet, str):
            raise ValueError("expected a single-letter substitution matrix")
        values = matrix.tolist()
        if any(int(value) != value for row in values for value in row):
            raise ValueError("fractional scores require explicit scaling")
        return cls(matrix.alphabet.encode("ascii"),
                   tuple(tuple(map(int, row)) for row in values))
