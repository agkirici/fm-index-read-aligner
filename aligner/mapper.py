"""Seed with exact matches, extend the candidates, score how unique the winner is."""
from dataclasses import dataclass

from .extend import MATCH, align
from .fmindex import FMIndex

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


@dataclass(frozen=True)
class Hit:
    position: int  # 0-based leftmost reference position
    reverse: bool
    score: int
    cigar: str
    mapq: int


class Mapper:
    def __init__(self, reference, seed_length=20, seed_step=10, max_seed_hits=20,
                 band=8, min_fraction=0.5):
        self.reference = reference.upper()
        self.index = FMIndex(self.reference)
        self.seed_length = seed_length
        self.seed_step = seed_step
        self.max_seed_hits = max_seed_hits
        self.band = band
        self.min_fraction = min_fraction

    def candidates(self, read):
        """Implied read start positions, one per cluster of nearby seed votes."""
        k = self.seed_length
        last = max(len(read) - k, 0)
        starts = set()
        for offset in sorted({*range(0, last + 1, self.seed_step), last}):
            lo, hi = self.index.search(read[offset:offset + k])
            if hi - lo > self.max_seed_hits:
                continue  # repetitive seed, uninformative
            starts.update(self.index.position(row) - offset for row in range(lo, hi))
        clustered = []
        for start in sorted(starts):
            if not clustered or start - clustered[-1] > self.band:
                clustered.append(start)
        return clustered

    def map(self, read):
        """Best Hit for the read, or None if nothing scores well enough."""
        read = read.upper()
        found = {}
        for reverse, seq in ((False, read), (True, reverse_complement(read))):
            for start in self.candidates(seq):
                left = max(start - 2 * self.band, 0)
                window = self.reference[left:start + len(seq) + 2 * self.band]
                result = align(seq, window, start - left, self.band)
                if result is None:
                    continue
                score, begin, cigar = result
                found[left + begin, reverse] = (score, cigar)
        if not found:
            return None
        ranked = sorted(found.items(), key=lambda item: -item[1][0])
        (position, reverse), (score, cigar) = ranked[0]
        perfect = MATCH * len(read)
        if score < self.min_fraction * perfect:
            return None
        second = ranked[1][1][0] if len(ranked) > 1 else 0
        # Heuristic: the gap between the best two scores, capped at 60.
        mapq = max(0, min(60, round(60 * (score - max(second, 0)) / (0.15 * perfect))))
        return Hit(position, reverse, score, cigar, mapq)
