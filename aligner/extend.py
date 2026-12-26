"""Banded affine-gap alignment: the whole read against a window of the reference."""

MATCH, MISMATCH, GAP_OPEN, GAP_EXTEND = 2, -3, -5, -1
NEG = float("-inf")


def align(read, window, offset, band):
    """Return (score, start_in_window, cigar) or None.

    The read must be used in full; the window ends are free. Only cells with
    |j - i - offset| <= band are filled. A gap of length k costs
    GAP_OPEN + k * GAP_EXTEND.
    """
    m, n = len(read), len(window)
    H = [{} for _ in range(m + 1)]
    E = [{} for _ in range(m + 1)]  # gap in the read (deletion, consumes reference)
    F = [{} for _ in range(m + 1)]  # gap in the reference (insertion, consumes read)
    back = {}

    def columns(i):
        return range(max(0, i + offset - band), min(n, i + offset + band) + 1)

    for j in columns(0):
        H[0][j] = 0
    for i in range(1, m + 1):
        for j in columns(i):
            opened = H[i].get(j - 1, NEG) + GAP_OPEN + GAP_EXTEND
            extended = E[i].get(j - 1, NEG) + GAP_EXTEND
            E[i][j] = max(opened, extended)
            back["E", i, j] = "E" if extended >= opened else "H"

            opened = H[i - 1].get(j, NEG) + GAP_OPEN + GAP_EXTEND
            extended = F[i - 1].get(j, NEG) + GAP_EXTEND
            F[i][j] = max(opened, extended)
            back["F", i, j] = "F" if extended >= opened else "H"

            diag = NEG
            if j > 0:
                pair = MATCH if read[i - 1] == window[j - 1] else MISMATCH
                diag = H[i - 1].get(j - 1, NEG) + pair
            H[i][j] = max(diag, E[i][j], F[i][j])
            back["H", i, j] = "M" if H[i][j] == diag else ("E" if H[i][j] == E[i][j] else "F")

    if not H[m]:
        return None
    end = max(H[m], key=H[m].get)
    score = H[m][end]
    if score == NEG:
        return None

    ops, state, i, j = [], "H", m, end
    while i > 0:
        step = back[state, i, j]
        if state == "H":
            if step == "M":
                ops.append("M")
                i, j = i - 1, j - 1
            else:
                state = step
        elif state == "E":
            ops.append("D")
            j -= 1
            state = step
        else:
            ops.append("I")
            i -= 1
            state = step
    return score, j, compress(reversed(ops))


def compress(ops):
    runs = []
    for op in ops:
        if runs and runs[-1][1] == op:
            runs[-1][0] += 1
        else:
            runs.append([1, op])
    return "".join(f"{n}{op}" for n, op in runs)
