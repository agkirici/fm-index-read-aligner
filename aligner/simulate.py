"""Made-up references and reads with a known true position."""
import random

from .mapper import reverse_complement


def reference(length, seed=1, repeat_length=500):
    rng = random.Random(seed)
    seq = "".join(rng.choice("ACGT") for _ in range(length))
    # Plant one exact repeat so that some reads are truly ambiguous.
    src, dst = length // 5, 3 * length // 5
    return seq[:dst] + seq[src:src + repeat_length] + seq[dst + repeat_length:]


def reads(ref, count, length=100, sub_rate=0.01, indel_rate=0.001, seed=2):
    """Yield (name, sequence, true_position, is_reverse)."""
    rng = random.Random(seed)
    for number in range(count):
        start = rng.randrange(0, len(ref) - length - 20)
        out, i = [], start
        while len(out) < length:
            roll = rng.random()
            if roll < indel_rate / 2:
                out.append(rng.choice("ACGT"))  # insertion
            elif roll < indel_rate:
                i += 1  # deletion
            elif roll < indel_rate + sub_rate:
                out.append(rng.choice("ACGT".replace(ref[i], "")))
                i += 1
            else:
                out.append(ref[i])
                i += 1
        seq = "".join(out)
        reverse = rng.random() < 0.5
        yield f"read{number}", reverse_complement(seq) if reverse else seq, start, reverse
