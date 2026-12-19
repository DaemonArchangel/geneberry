"""Scalar affine-gap pairwise alignment with rolling score rows.

Three explicit states represent symbol pairs, insertions and deletions.
Traceback uses one packed predecessor byte per matrix cell rather than
storing the full integer score matrices.
"""

from ..alignment import (
    Alignment, AlignmentMode, AlignmentOptions, AlignmentResult, Edit, EditKind,
)
from ..batch import SequenceView
from ..record import Span
from ..sequence import Alphabet, Sequence


_MATCH, _INSERT, _DELETE, _STOP = range(4)
Score = int | None


def _best(a: Score, b: Score, c: Score) -> tuple[Score, int]:
    # On ties, keep the first state: match, insertion, deletion.
    score: Score = None
    state = _STOP
    for candidate_state, value in enumerate((a, b, c)):
        if value is not None and (score is None or value > score):
            score, state = value, candidate_state
    return score, state


def _penalize(value: Score, cost: int) -> Score:
    return None if value is None else value - cost


def align(
    query: Sequence | SequenceView,
    target: Sequence | SequenceView,
    options: AlignmentOptions,
    traceback_cell_limit: int | None,
) -> AlignmentResult:
    if (
        query.alphabet is not Alphabet.UNKNOWN
        and target.alphabet is not Alphabet.UNKNOWN
        and query.alphabet is not target.alphabet
    ):
        raise ValueError("alignment requires compatible sequence alphabets")

    q, t = query.data, target.data
    # Keep the original traversal for deterministic traceback ties.
    swapped = not options.traceback and len(t) > len(q)
    if swapped:
        q, t = t, q
    matrix = options.matrix
    if matrix is not None:
        index = {symbol: i for i, symbol in enumerate(matrix.symbols)}
        if any(symbol not in index for data in (q, t) for symbol in data):
            raise ValueError("sequence symbol absent from substitution matrix")
        rows = tuple(zip(*matrix.rows)) if swapped else matrix.rows
    n, m = len(q), len(t)
    columns = m + 1
    cells = (n + 1) * columns
    local = options.mode is AlignmentMode.LOCAL
    op, ext = options.gap_open, options.gap_extend
    trace: bytearray | None = None
    if options.traceback:
        if traceback_cell_limit is not None and cells > traceback_cell_limit:
            raise ValueError("reference traceback cell limit exceeded; use score-only or smaller inputs")
        # Two bits each for pair, insertion and deletion. 11 means stop.
        trace = bytearray([0x3F]) * cells

    # Row zero. Global alignment charges for leading gaps; local alignment
    # can start at any symbol boundary for free.
    prev_m: list[Score] = [0 if local else None] * columns
    prev_i: list[Score] = [None] * columns
    prev_d: list[Score] = [None] * columns
    prev_m[0] = 0
    if not local:
        for j in range(1, columns):
            prev_d[j] = -op - (j - 1) * ext
            if trace is not None:
                trace[j] = 0x0F | ((_MATCH if j == 1 else _DELETE) << 4)

    best_score = 0
    best_i, best_j, best_state = 0, 0, _MATCH

    for i in range(1, n + 1):
        cur_m: list[Score] = [None] * columns
        cur_i: list[Score] = [None] * columns
        cur_d: list[Score] = [None] * columns
        base = i * columns
        if local:
            cur_m[0] = 0
        else:
            cur_i[0] = -op - (i - 1) * ext
            if trace is not None:
                trace[base] = 0x33 | ((_MATCH if i == 1 else _INSERT) << 2)

        row = rows[index[q[i - 1]]] if matrix is not None else None
        for j in range(1, columns):
            diagonal, pm = _best(prev_m[j - 1], prev_i[j - 1], prev_d[j - 1])
            if row is None:
                substitution = options.match if q[i - 1] == t[j - 1] else options.mismatch
            else:
                substitution = row[index[t[j - 1]]]
            match = None if diagonal is None else diagonal + substitution

            insertion, pi = _best(
                _penalize(prev_m[j], op),
                _penalize(prev_i[j], ext),
                _penalize(prev_d[j], op),
            )
            deletion, pd = _best(
                _penalize(cur_m[j - 1], op),
                _penalize(cur_i[j - 1], op),
                _penalize(cur_d[j - 1], ext),
            )

            if local:
                if match is None or match <= 0:
                    match, pm = 0, _STOP
                if insertion is not None and insertion <= 0:
                    insertion, pi = None, _STOP
                if deletion is not None and deletion <= 0:
                    deletion, pd = None, _STOP

            cur_m[j], cur_i[j], cur_d[j] = match, insertion, deletion
            if trace is not None:
                offset = base + j
                trace[offset] = pm | (pi << 2) | (pd << 4)

            if local:
                score, state = _best(match, insertion, deletion)
                if score is not None and score > best_score:
                    best_score, best_i, best_j, best_state = score, i, j, state

        prev_m, prev_i, prev_d = cur_m, cur_i, cur_d

    if not local:
        score, state = _best(prev_m[m], prev_i[m], prev_d[m])
        if score is None:
            raise RuntimeError("global alignment end state is unreachable")
        best_score, best_i, best_j, best_state = score, n, m, state

    if trace is None:
        return AlignmentResult(best_score)

    # Walk backwards, coalescing adjacent edit operations as we go.
    i, j, state = best_i, best_j, best_state
    runs: list[tuple[EditKind, int]] = []
    while state != _STOP:
        predecessor = (trace[i * columns + j] >> (2 * state)) & 3
        if predecessor == _STOP:
            break
        if state == _MATCH:
            kind = EditKind.MATCH if q[i - 1] == t[j - 1] else EditKind.MISMATCH
            i, j = i - 1, j - 1
        elif state == _INSERT:
            kind = EditKind.INSERTION
            i -= 1
        else:
            kind = EditKind.DELETION
            j -= 1

        if runs and runs[-1][0] is kind:
            runs[-1] = (kind, runs[-1][1] + 1)
        else:
            runs.append((kind, 1))
        state = predecessor

    return AlignmentResult(
        best_score,
        Alignment(
            Span(i, best_i),
            Span(j, best_j),
            tuple(Edit(kind, length) for kind, length in reversed(runs)),
        ),
    )
