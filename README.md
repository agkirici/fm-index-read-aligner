# fm-index-read-aligner

A short-read DNA aligner written from scratch in Python, standard library only.
It shows how tools in the BWA family find where a sequencing read came from.

## How it works
1. **Index.** Suffix array by prefix doubling, then the Burrows-Wheeler transform,
   with checkpointed occurrence counts and a sampled suffix array.
2. **Seed.** Exact 20-base pieces of the read are found by backward search, on both
   strands. Seeds that hit too many places are skipped.
3. **Extend.** Banded dynamic programming with affine gap penalties aligns the whole
   read around each candidate and returns a CIGAR string.
4. **Score confidence.** Mapping quality comes from the gap between the best and
   second best alignment. A read from an exact repeat gets 0.

## Run it
```
python3 -m aligner demo --reads 2000
python3 -m aligner align reference.fa reads.fq > out.sam
python3 -m unittest
```

## Results on made-up data
200,000-base random reference with one planted repeat; 2,000 reads of 100 bases,
1% substitutions, 0.1% indels:

| Measure | Result |
|---|---|
| Reads mapped | 2000 / 2000 |
| Correct position and strand (within 5 bases) | 1995 / 2000 |
| Correct among reads with MAPQ 30 or higher | 1993 / 1993 |

Speed was a few hundred reads per second on a laptop.

## Limits
- A learning-scale tool, not a replacement for BWA or minimap2.
- Single reference sequence, single-end reads; base qualities are not used in scoring.
- The index is rebuilt on each run, so it suits references up to about a megabase.
- Mapping quality is a heuristic, not a calibrated probability.
- A random reference is much easier than a real genome.
