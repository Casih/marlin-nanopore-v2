"""Write an example library design made of random DNA sequences.

usage: make_example_library.py out.csv [n_variants] [seed] [n_near_duplicates] [prefix]
defaults: 400 variants, seed 1, 40 near duplicates, no prefix

A library design is a CSV with one row per variant. The pipeline needs one thing from it: the DNA
sequence of each variant, which is the bases found between the two flanks of the graph (the end of
SPACER2 and the start of SPACER3 in ref.gfa). The sequences may be written on the strand of the
graph or on the opposite strand (config key insert_revcomp). The example has two columns:

  variant_id  ID of the variant, any text; here var0001, var0002, ... The column is optional:
              without it the row number, counted from 0, is the ID.
  sequence    DNA of the variant (required)

A design may have more columns. The pipeline ignores them.

Every sequence is random and 30 to 240 nt long: 30 nt plus a tail drawn from an exponential
distribution with a mean of 45 nt, capped at 240 nt. No sequence occurs twice. The last
n_near_duplicates variants are copies of earlier ones with 1 to 3 substitutions, so that the test
also covers variants that are hard to tell apart. The same arguments give the same file.

prefix: bases that every sequence starts with, at most 15 ('-' = none). They count towards the
length, and the substitutions never change them. Give a prefix to make a library whose first
bases lie inside a flank of the graph (config key insert_prefix).
"""
import csv
import random
import sys

MIN_NT, MAX_NT, MEAN_TAIL = 30, 240, 45.0
MAX_PREFIX = MIN_NT // 2

if not 2 <= len(sys.argv) <= 6 or sys.argv[1] in ("-h", "--help"):
    sys.exit(__doc__)
out = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 400
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
n_dup = int(sys.argv[4]) if len(sys.argv) > 4 else 40
prefix = sys.argv[5].upper() if len(sys.argv) > 5 and sys.argv[5] != "-" else ""
if not 0 <= n_dup < n:
    sys.exit(f"n_near_duplicates ({n_dup}) must be 0 or more and smaller than n_variants ({n}); "
             "the default of n_near_duplicates is 40")
if set(prefix) - set("ACGT"):
    sys.exit(f"prefix may hold only the bases A, C, G and T, got {sys.argv[5]!r}")
if len(prefix) > MAX_PREFIX:
    sys.exit(f"prefix may be at most {MAX_PREFIX} nt long")
rng = random.Random(seed)


def random_sequence():
    length = min(MAX_NT, MIN_NT + int(rng.expovariate(1 / MEAN_TAIL)))
    return prefix + "".join(rng.choice("ACGT") for _ in range(length - len(prefix)))


def near_duplicate(seq):
    s = list(seq)
    for pos in rng.sample(range(len(prefix), len(s)), rng.randint(1, 3)):  # never inside the prefix
        s[pos] = rng.choice([b for b in "ACGT" if b != s[pos]])
    return "".join(s)


seqs, seen = [], set()
while len(seqs) < n - n_dup:
    s = random_sequence()
    if s not in seen:
        seen.add(s)
        seqs.append(s)
while len(seqs) < n:
    s = near_duplicate(rng.choice(seqs[: n - n_dup]))
    if s not in seen:
        seen.add(s)
        seqs.append(s)

digits = max(4, len(str(n)))
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["variant_id", "sequence"])
    for i, s in enumerate(seqs):
        # IDs count from 1, so the number in an ID never equals the row number (variant_idx)
        w.writerow([f"var{i + 1:0{digits}d}", s])
print(f"{len(seqs)} random variants ({n_dup} near duplicates) -> {out}")
