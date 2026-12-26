import random
import re
import unittest

from aligner import simulate
from aligner.extend import GAP_EXTEND, GAP_OPEN, MATCH, MISMATCH, align
from aligner.fmindex import FMIndex
from aligner.mapper import Mapper, reverse_complement


def rescore(read, window, start, cigar):
    i, j, score = 0, start, 0
    for count, op in re.findall(r"(\d+)([MID])", cigar):
        count = int(count)
        if op == "M":
            for _ in range(count):
                score += MATCH if read[i] == window[j] else MISMATCH
                i, j = i + 1, j + 1
        else:
            score += GAP_OPEN + count * GAP_EXTEND
            if op == "I":
                i += count
            else:
                j += count
    return i, score


class IndexTests(unittest.TestCase):
    def test_search_matches_brute_force(self):
        rng = random.Random(0)
        text = "".join(rng.choice("ACGT") for _ in range(2000))
        index = FMIndex(text)
        for _ in range(200):
            length = rng.randint(1, 12)
            pattern = "".join(rng.choice("ACGT") for _ in range(length))
            expected = [i for i in range(len(text)) if text.startswith(pattern, i)]
            lo, hi = index.search(pattern)
            self.assertEqual(sorted(index.position(r) for r in range(lo, hi)), expected)

    def test_unknown_letter_has_no_match(self):
        self.assertEqual(FMIndex("ACGTACGT").search("ACNG"), (0, 0))


class ExtendTests(unittest.TestCase):
    def test_cigar_reproduces_the_score(self):
        rng = random.Random(3)
        for _ in range(100):
            window = "".join(rng.choice("ACGT") for _ in range(60))
            read = list(window[10:50])
            for _ in range(3):
                at = rng.randrange(len(read))
                kind = rng.choice(["sub", "ins", "del"])
                if kind == "sub":
                    read[at] = rng.choice("ACGT")
                elif kind == "ins":
                    read.insert(at, rng.choice("ACGT"))
                else:
                    del read[at]
            read = "".join(read)
            score, start, cigar = align(read, window, 10, 8)
            used, again = rescore(read, window, start, cigar)
            self.assertEqual((used, again), (len(read), score))

    def test_deletion_is_reported(self):
        window = "TTGACCGTAGGCATCAGTACGATCGGATCCAAGT"
        read = window[:15] + window[18:]
        self.assertEqual(align(read, window, 0, 8)[2], "15M3D16M")


class MapperTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = simulate.reference(20_000, repeat_length=300)
        cls.mapper = Mapper(cls.ref)

    def test_both_strands(self):
        piece = self.ref[1000:1100]
        forward = self.mapper.map(piece)
        backward = self.mapper.map(reverse_complement(piece))
        self.assertEqual((forward.position, forward.reverse, forward.cigar), (1000, False, "100M"))
        self.assertEqual((backward.position, backward.reverse), (1000, True))

    def test_repeat_gets_zero_mapq(self):
        self.assertEqual(self.mapper.map(self.ref[4050:4150]).mapq, 0)

    def test_noise_is_unmapped(self):
        rng = random.Random(9)
        self.assertIsNone(self.mapper.map("".join(rng.choice("ACGT") for _ in range(100))))

    def test_accuracy_on_simulated_reads(self):
        confident = right = 0
        for _, seq, position, reverse in simulate.reads(self.ref, 200):
            hit = self.mapper.map(seq)
            if hit and hit.mapq >= 30:
                confident += 1
                right += hit.reverse == reverse and abs(hit.position - position) <= 5
        self.assertGreater(confident, 180)
        self.assertGreaterEqual(right / confident, 0.99)


if __name__ == "__main__":
    unittest.main()
