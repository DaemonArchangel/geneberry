"""The portable, ungapped sequence representation."""

from dataclasses import dataclass
from enum import Enum


class Alphabet(str, Enum):
    DNA = "dna"
    RNA = "rna"
    PROTEIN = "protein"
    UNKNOWN = "unknown"


_SYMBOLS = {
    Alphabet.DNA: b"ACGTRYSWKMBDHVN",
    Alphabet.RNA: b"ACGURYSWKMBDHVN",
    Alphabet.PROTEIN: b"ACDEFGHIKLMNPQRSTVWYBXZJUO*",
    Alphabet.UNKNOWN: b"ABCDEFGHIJKLMNOPQRSTUVWXYZ*",
}


@dataclass(frozen=True, slots=True)
class Sequence:
    """Immutable uppercase ASCII bytes, one byte per biological symbol.

    No alphabet inference, whitespace removal or gap insertion occurs here.
    Parsers handle formatting; algorithms require an appropriate alphabet.
    """

    data: bytes
    alphabet: Alphabet = Alphabet.UNKNOWN

    def __post_init__(self) -> None:
        if not isinstance(self.data, bytes):
            raise TypeError("sequence data must be bytes")
        if not isinstance(self.alphabet, Alphabet):
            raise TypeError("alphabet must be an Alphabet")
        data = self.data.upper()
        if data.translate(None, _SYMBOLS[self.alphabet]):
            raise ValueError(f"invalid symbol in {self.alphabet.value} sequence")
        object.__setattr__(self, "data", data)

    @classmethod
    def from_text(
        cls, text: str, alphabet: Alphabet = Alphabet.UNKNOWN
    ) -> "Sequence":
        return cls(text.encode("ascii"), alphabet)

    def __len__(self) -> int:
        return len(self.data)

    def __str__(self) -> str:
        return self.data.decode("ascii")

    def view(self) -> memoryview:
        """Expose a read-only, contiguous buffer for native extensions."""
        return memoryview(self.data)
