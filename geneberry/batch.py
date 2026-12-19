"""Contiguous immutable payload and native-endian 64-bit offsets."""

from array import array
from dataclasses import dataclass
from typing import Iterable, Iterator

from .sequence import Alphabet, Sequence


@dataclass(frozen=True, slots=True)
class SequenceView:
    data: memoryview
    alphabet: Alphabet

    def __len__(self) -> int:
        return len(self.data)


@dataclass(frozen=True, slots=True, init=False)
class SequenceBatch:
    data: bytes
    _offsets: bytes
    alphabet: Alphabet

    def __init__(self, sequences: Iterable[Sequence]):
        offsets = array("Q", [0])
        chunks = []
        alphabet = None
        for seq in sequences:
            if not isinstance(seq, Sequence):
                raise TypeError("expected Sequence objects")
            if alphabet is None:
                alphabet = seq.alphabet
            if seq.alphabet is not alphabet:
                raise ValueError("all sequences must share one alphabet")
            chunks.append(seq.data)
            offsets.append(offsets[-1] + len(seq))
        object.__setattr__(self, "alphabet", alphabet or Alphabet.UNKNOWN)
        object.__setattr__(self, "data", b"".join(chunks))
        object.__setattr__(self, "_offsets", offsets.tobytes())

    @property
    def offsets(self) -> memoryview:
        return memoryview(self._offsets).cast("Q")

    def __len__(self) -> int:
        return len(self._offsets) // 8 - 1

    def __iter__(self) -> Iterator[SequenceView]:
        data, offsets = memoryview(self.data), self.offsets
        for i in range(len(self)):
            yield SequenceView(data[offsets[i]:offsets[i + 1]], self.alphabet)


def _groups(
    records: Iterable[tuple[Sequence, ...]], max_records: int, max_bytes: int
) -> Iterator[list[tuple[Sequence, ...]]]:
    if type(max_records) is not int or type(max_bytes) is not int or min(max_records, max_bytes) < 1:
        raise ValueError("batch limits must be positive integers")
    pending: list[tuple[Sequence, ...]] = []
    size = 0
    for record in records:
        length = sum(map(len, record))
        if pending and (size + length > max_bytes or any(
            a.alphabet is not b.alphabet for a, b in zip(pending[0], record)
        )):
            yield pending
            pending = []
            size = 0
        if length > max_bytes:
            raise ValueError("one record or pair exceeds max_bytes")
        pending.append(record)
        size += length
        if len(pending) == max_records or size == max_bytes:
            yield pending
            pending = []
            size = 0
    if pending:
        yield pending


def batches(
    sequences: Iterable[Sequence], *, max_records: int = 1024,
    max_bytes: int = 4 * 1024 * 1024,
) -> Iterator[SequenceBatch]:
    """Limit total sequence bytes and count, preserving input order."""
    for group in _groups(((seq,) for seq in sequences), max_records, max_bytes):
        batch = SequenceBatch(item[0] for item in group)
        group.clear()
        yield batch
        del batch


def paired_batches(
    pairs: Iterable[tuple[Sequence, Sequence]], *, max_pairs: int = 1024,
    max_bytes: int = 4 * 1024 * 1024,
) -> Iterator[tuple[SequenceBatch, SequenceBatch]]:
    """Split both sides together, counting combined query and target bytes."""
    for group in _groups(((q, t) for q, t in pairs), max_pairs, max_bytes):
        queries = SequenceBatch(item[0] for item in group)
        targets = SequenceBatch(item[1] for item in group)
        group.clear()
        yield queries, targets
        del queries, targets
