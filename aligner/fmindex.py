"""FM-index: suffix array, Burrows-Wheeler transform, backward search."""
from collections import Counter

OCC_STEP = 64
SA_STEP = 8


def suffix_array(text):
    """Prefix doubling, O(n log^2 n). Text must end with a unique '$'."""
    n = len(text)
    order = list(range(n))
    rank = [ord(c) for c in text]
    k = 1
    while True:
        keys = [(rank[i], rank[i + k] if i + k < n else -1) for i in range(n)]
        order.sort(key=keys.__getitem__)
        new = [0] * n
        for a, b in zip(order, order[1:]):
            new[b] = new[a] + (keys[a] != keys[b])
        rank = new
        if rank[order[-1]] == n - 1:
            return order
        k *= 2


class FMIndex:
    def __init__(self, sequence):
        text = sequence + "$"
        sa = suffix_array(text)
        self.length = len(sequence)
        self.bwt = "".join(text[i - 1] for i in sa)
        counts = Counter(self.bwt)
        self.first = {}
        total = 0
        for c in sorted(counts):
            self.first[c] = total
            total += counts[c]
        running = dict.fromkeys(counts, 0)
        self.checkpoints = []
        for i, c in enumerate(self.bwt):
            if i % OCC_STEP == 0:
                self.checkpoints.append(dict(running))
            running[c] += 1
        self.checkpoints.append(dict(running))
        # Keep only every SA_STEP-th text position; recover the rest by LF walking.
        self.samples = {row: pos for row, pos in enumerate(sa) if pos % SA_STEP == 0}

    def occ(self, c, i):
        """Occurrences of c in bwt[:i]."""
        block = i // OCC_STEP
        return self.checkpoints[block][c] + self.bwt.count(c, block * OCC_STEP, i)

    def search(self, pattern):
        """Half-open suffix array interval of rows that start with pattern."""
        lo, hi = 0, len(self.bwt)
        for c in reversed(pattern):
            if c not in self.first:
                return 0, 0
            lo = self.first[c] + self.occ(c, lo)
            hi = self.first[c] + self.occ(c, hi)
            if lo >= hi:
                return 0, 0
        return lo, hi

    def position(self, row):
        steps = 0
        while row not in self.samples:
            c = self.bwt[row]
            row = self.first[c] + self.occ(c, row)
            steps += 1
        return self.samples[row] + steps
