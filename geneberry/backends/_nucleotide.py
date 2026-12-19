"""Reference table-aware nucleotide operations; no platform-specific kernels."""

from functools import lru_cache
from itertools import product

from ..record import Span
from ..sequence import Alphabet, Sequence
from ..translation import ORF, ORFOptions, Strand, TranslationOptions


# Genetic code table 1, ordered by the Cartesian product T,C,A,G.
# Reference: https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
_BASES = b"TCAG"
_AMINO_ACIDS = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODE = {bytes(codon): aa for codon, aa in zip(product(_BASES, repeat=3), _AMINO_ACIDS)}
_CODES = {
    1: _CODE,
    2: {**_CODE, b"ATA": ord("M"), b"TGA": ord("W"), b"AGA": ord("*"), b"AGG": ord("*")},
    11: _CODE,
}
_STARTS = {
    1: {b"ATG", b"CTG", b"TTG"},
    2: {b"ATT", b"ATC", b"ATA", b"ATG", b"GTG"},
    11: {b"TTG", b"CTG", b"ATT", b"ATC", b"ATA", b"ATG", b"GTG"},
}
_EXPANSIONS = {
    ord(symbol): bases
    for symbol, bases in {
        "A": b"A", "C": b"C", "G": b"G", "T": b"T",
        "R": b"AG", "Y": b"CT", "S": b"GC", "W": b"AT",
        "K": b"GT", "M": b"AC", "B": b"CGT", "D": b"AGT",
        "H": b"ACT", "V": b"ACG", "N": b"ACGT",
    }.items()
}
_COMPLEMENT = bytes.maketrans(b"ACGTRYSWKMBDHVN", b"TGCAYRSWMKVHDBN")
_STOP = ord("*")
_UNKNOWN_AA = ord("X")


def _require_table(table: int) -> None:
    if table not in _CODES:
        raise NotImplementedError(f"reference backend does not support genetic code table {table}")


def _dna(sequence: Sequence) -> bytes:
    if sequence.alphabet not in (Alphabet.DNA, Alphabet.RNA):
        raise ValueError("nucleotide operations require an explicit DNA or RNA alphabet")
    return sequence.data.replace(b"U", b"T") if sequence.alphabet is Alphabet.RNA else sequence.data


@lru_cache(maxsize=4096)
def _amino_acid(codon: bytes, table: int) -> int:
    code = _CODES[table]
    amino = code.get(codon)
    if amino is not None:
        return amino
    candidates = {
        code[bytes(concrete)]
        for concrete in product(*(_EXPANSIONS[base] for base in codon))
    }
    return next(iter(candidates)) if len(candidates) == 1 else _UNKNOWN_AA


def translate(sequence: Sequence, options: TranslationOptions) -> Sequence:
    _require_table(options.table)
    data = _dna(sequence)[options.frame:]
    if len(data) % 3 and not options.allow_partial:
        raise ValueError("incomplete trailing codon; set allow_partial to discard it")
    result = bytearray(
        _amino_acid(data[i:i + 3], options.table) for i in range(0, len(data) - 2, 3)
    )
    return Sequence(bytes(result), Alphabet.PROTEIN)


def find_orfs(sequence: Sequence, options: ORFOptions) -> tuple[ORF, ...]:
    """Enumerate starts up to the next definite stop, in each selected frame.

    This is a literal linear-sequence ORF scan, not a CDS or gene prediction
    procedure. No circular wraparound or annotation-based splicing occurs.
    """
    _require_table(options.table)
    original = _dna(sequence)
    n = len(original)
    starts = _STARTS[options.table] if options.alternative_starts else {b"ATG"}
    results: list[ORF] = []

    def emit(
        begin: int, end: int, strand: Strand, frame: int,
        has_start: bool, has_stop: bool,
    ) -> None:
        if end <= begin or end - begin < options.min_length_nt:
            return
        span = Span(begin, end) if strand is Strand.FORWARD else Span(n - end, n - begin)
        results.append(ORF(span, strand, frame, has_start, has_stop))

    for strand in options.strands:
        data = original if strand is Strand.FORWARD else original.translate(_COMPLEMENT)[::-1]
        for frame in range(3):
            if frame + 3 > n:
                continue
            end = frame + ((n - frame) // 3) * 3
            pending: list[int] = []
            at_left_edge = True
            for offset in range(frame, end, 3):
                codon = data[offset:offset + 3]
                if _amino_acid(codon, options.table) == _STOP:
                    stop_end = offset + 3
                    if pending:
                        for begin in pending:
                            emit(begin, stop_end, strand, frame, True, True)
                    elif options.include_partial and at_left_edge and offset > frame:
                        emit(frame, stop_end, strand, frame, False, True)
                    pending.clear()
                    at_left_edge = False
                elif codon in starts:
                    pending.append(offset)
            if options.include_partial:
                if pending:
                    for begin in pending:
                        emit(begin, end, strand, frame, True, False)
                elif at_left_edge:
                    emit(frame, end, strand, frame, False, False)

    return tuple(results)
