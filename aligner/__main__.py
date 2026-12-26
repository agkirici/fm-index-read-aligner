"""Command line: `python -m aligner demo` or `python -m aligner align ref.fa reads.fq`."""
import argparse
import sys
import time

from . import simulate
from .mapper import Mapper, reverse_complement


def read_fasta(path):
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    sys.exit("only single-sequence FASTA files are supported")
                name = line[1:].split()[0]
            else:
                parts.append(line.strip())
    if name is None:
        sys.exit("not a FASTA file")
    return name, "".join(parts)


def read_fastq(path):
    with open(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            seq = handle.readline().strip()
            handle.readline()
            qual = handle.readline().strip()
            yield header[1:].split()[0], seq, qual


def sam_line(name, seq, qual, ref_name, hit):
    if hit is None:
        return "\t".join([name, "4", "*", "0", "0", "*", "*", "0", "0", seq, qual])
    if hit.reverse:
        seq, qual = reverse_complement(seq), qual[::-1]
    return "\t".join([name, "16" if hit.reverse else "0", ref_name, str(hit.position + 1),
                      str(hit.mapq), hit.cigar, "*", "0", "0", seq, qual,
                      f"AS:i:{hit.score}"])


def demo(args):
    ref = simulate.reference(args.reference_length)
    started = time.perf_counter()
    mapper = Mapper(ref)
    built = time.perf_counter() - started
    total = mapped = correct = confident = confident_correct = 0
    started = time.perf_counter()
    for _, seq, position, reverse in simulate.reads(ref, args.reads):
        total += 1
        hit = mapper.map(seq)
        if hit is None:
            continue
        mapped += 1
        right = hit.reverse == reverse and abs(hit.position - position) <= 5
        correct += right
        if hit.mapq >= 30:
            confident += 1
            confident_correct += right
    spent = time.perf_counter() - started
    print(f"index built in {built:.1f}s for {len(ref):,} bases")
    print(f"mapped {mapped}/{total}, correct {correct}/{total}")
    print(f"MAPQ>=30: {confident_correct}/{confident} correct")
    print(f"{total / spent:.0f} reads per second")


def main():
    parser = argparse.ArgumentParser(prog="aligner", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    one = commands.add_parser("demo", help="simulate reads, align them, report accuracy")
    one.add_argument("--reference-length", type=int, default=200_000)
    one.add_argument("--reads", type=int, default=500)
    two = commands.add_parser("align", help="align FASTQ reads to a FASTA reference, write SAM")
    two.add_argument("reference")
    two.add_argument("reads")
    args = parser.parse_args()
    if args.command == "demo":
        return demo(args)
    ref_name, ref = read_fasta(args.reference)
    mapper = Mapper(ref)
    print(f"@HD\tVN:1.6\n@SQ\tSN:{ref_name}\tLN:{len(ref)}")
    for name, seq, qual in read_fastq(args.reads):
        print(sam_line(name, seq, qual, ref_name, mapper.map(seq)))


if __name__ == "__main__":
    main()
