"""Simulate nanopore reads of a barcoded plasmid pool, with a truth table.

usage: simulate_reads.py ref.gfa library.csv out_dir [n_barcodes] [mean_reads] [seed] [bitflip_rate]
                         [dropout_frac] [insert_revcomp] [insert_prefix] [hard_variants]
defaults: 1500 barcodes, 6 reads per barcode on average, seed 7, bitflip_rate 0, dropout_frac 0,
          insert_revcomp 0, no insert_prefix, no hard_variants file

Writes out_dir/fastq/<run>/part_<k>.fastq.gz for three runs (the header tags are separated by tabs,
as dorado writes them) and out_dir/truth.tsv with one row per barcode:
  barcode            the 30 bits of the barcode
  variant_idx        row number (0 based) of the library variant that the barcode carries
  variant2_idx       second variant of a barcode that carries two (the last 20 barcodes)
  n_reads_simulated  number of reads simulated for the barcode
  hard               True for the first 100 barcodes, which carry hard variants (see below)
  collision          True for a barcode that carries two different variants; each of its reads comes
                     from the second variant with a probability of 0.4. There is none when fewer than
                     two variants have a barcode.

Every molecule follows the graph from UPSTREAM to SPACER2 and takes one segment of every bit on the
way, then holds the variant and SPACER3. The graph needs 30 bits (BIT0 to BIT29). They may run from
bit 0 upwards, as in ref.gfa, or from bit 29 down to bit 0, as in a graph that scripts/make_gfa.py
writes for a plasmid with the variant on the side of bit 0, and segments may lie between them. The
barcode of the truth table has bit 0 first in both cases.
Every N of a segment is replaced by a random base, drawn for every read.
Error model: substitutions, deletions and insertions at random positions, at a rate of 1 to 8 % that
is drawn for each read; more deletions inside homopolymer runs; reads of either strand; up to 29 nt
missing at each end; junk reads (8 % of the number of plasmid reads) that are random sequence or
a molecule cut off after 1000 to 4000 nt.

bitflip_rate: fraction of the reads whose barcode has one wrong bit.
dropout_frac: fraction of the library variants that get no barcode at all.
insert_revcomp and insert_prefix mean the same as the config keys of the pipeline. insert_revcomp
is 0 or 1. With 1 the library is written on the strand opposite to ref.gfa, so the molecule carries
the reverse complement of the library sequence. insert_prefix is the bases that open every library
sequence but lie inside a flank of the graph ('-' = none), so the molecule carries the sequence
without them. The script stops if a library sequence does not start with the prefix, or if the flank
does not hold the prefix: with insert_revcomp 0 SPACER2 must end with it, with insert_revcomp 1
SPACER3 must start with its reverse complement.

The first 100 barcodes carry hard variants: variants that have another variant of the library within
3 edits. hard_variants is a file with the row numbers of the hard variants (0 based, one per line;
'-' = no file). Without a file they are found by comparing all pairs, which is done for a library of
up to 5000 variants. If there is no hard variant, the first 100 barcodes carry any variant and the
column hard is False.
"""
import gzip
import os
import random
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from common import bit_names, load_gfa_segments, read_library, revcomp  # noqa: E402

import pandas as pd  # noqa: E402

if not 4 <= len(sys.argv) <= 12:
    sys.exit(f"simulate_reads.py takes 3 to 11 arguments, {len(sys.argv) - 1} given\n\n{__doc__}")
gfa, lib_csv, out = sys.argv[1:4]
n_bc = int(sys.argv[4]) if len(sys.argv) > 4 else 1500
mean_reads = float(sys.argv[5]) if len(sys.argv) > 5 else 6
seed = int(sys.argv[6]) if len(sys.argv) > 6 else 7
bitflip = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0  # reads whose barcode carries one wrong bit
dropout = float(sys.argv[8]) if len(sys.argv) > 8 else 0.0
if n_bc < 1 or mean_reads <= 0 or not 0 <= bitflip <= 1 or not 0 <= dropout < 1:
    sys.exit("n_barcodes must be 1 or more, mean_reads above 0, bitflip_rate 0 to 1 and dropout_frac 0 to "
             "below 1 (the last two are fractions, not per cent)")
if len(sys.argv) > 9 and sys.argv[9] not in ("0", "1"):
    sys.exit(f"insert_revcomp must be 0 or 1, not {sys.argv[9]!r}")
insert_revcomp = len(sys.argv) > 9 and sys.argv[9] == "1"
insert_prefix = sys.argv[10].upper() if len(sys.argv) > 10 and sys.argv[10] != "-" else ""
hard_path = sys.argv[11] if len(sys.argv) > 11 and sys.argv[11] != "-" else ""
if hard_path and not os.path.isfile(hard_path):
    sys.exit(f"hard_variants file not found: {hard_path}")
rng = random.Random(seed)

segs = load_gfa_segments(gfa)
after = {}  # segment -> the segments it is linked to
with open(gfa, encoding="utf-8-sig") as fh:
    for f in map(str.split, fh):
        if len(f) > 3 and f[0] == "L":
            after.setdefault(f[1], set()).add(f[3])
# `way` is the way of a molecule from UPSTREAM to SPACER2: the number of a bit where the graph offers
# the two segments of a bit, and the name of the segment where it offers a single one
BIT = re.compile(r"BIT(\d+)(ON|OFF)")
absent = [name for name in ("UPSTREAM", "SPACER2", "SPACER3") if name not in segs]
problem = f"missing segments: {', '.join(absent)}" if absent else ""
if not problem and bit_names(segs) != list(range(30)):
    problem = f"it has the bits {bit_names(segs)}"
way, name = [], "UPSTREAM"
while not problem and name != "SPACER2":
    options = sorted(after.get(name, ()))
    numbers = {m.group(1) for m in map(BIT.fullmatch, options) if m}
    if len(options) == 2 and len(numbers) == 1:
        way.append(int(numbers.pop()))
        name = f"BIT{way[-1]}ON"
    elif len(options) == 1 and not numbers and options[0] in segs:
        name = options[0]
        way.append(name)
    else:
        problem = f"the segments after {name} are {options}"
    if len(way) > len(segs):
        problem = "its links form a circle"
if not problem and sorted(x for x in way if isinstance(x, int)) != list(range(30)):
    problem = "a molecule does not pass every bit once on the way from UPSTREAM to SPACER2"
if problem:
    sys.exit(f"{gfa} does not have a layout that this script simulates: UPSTREAM, 30 bits (BIT0 to BIT29) in "
             f"rising or in falling order, SPACER2, the variant, SPACER3 ({problem})")
try:
    _, lib, _ = read_library(lib_csv)
except ValueError as err:  # read_library names the file and what is wrong with it
    sys.exit(str(err))
if not lib:
    sys.exit(f"{lib_csv} holds no variant")


def on_graph_strand(seq):
    """Library sequence -> the bases found between SPACER2 and SPACER3 on the strand of ref.gfa."""
    if insert_prefix:
        if not seq.startswith(insert_prefix):
            sys.exit(f"library sequence does not start with {insert_prefix}: {seq[:20]}...")
        seq = seq[len(insert_prefix):]
    return revcomp(seq) if insert_revcomp else seq


if insert_prefix and insert_revcomp and not segs["SPACER3"].startswith(revcomp(insert_prefix)):
    sys.exit(f"SPACER3 does not start with the reverse complement of insert_prefix ({insert_prefix})")
if insert_prefix and not insert_revcomp and not segs["SPACER2"].endswith(insert_prefix):
    sys.exit(f"SPACER2 does not end with insert_prefix ({insert_prefix})")
inserts = [on_graph_strand(s) for s in lib]


def random_n(seq):
    """The sequence of a segment with a random base in place of every N."""
    return "".join(rng.choice("ACGT") if c == "N" else c for c in seq)


def construct(bits, insert):
    parts = [random_n(segs["UPSTREAM"])]
    for step in way:  # the state of a bit is looked up by the number of the bit
        parts.append(segs[f"BIT{step}{'ON' if bits[step] == '1' else 'OFF'}"] if isinstance(step, int)
                     else random_n(segs[step]))
    parts += [insert, random_n(segs["SPACER3"])]
    return "".join(parts)


def mutate(s, e):
    out, i = [], 0
    while i < len(s):
        c = s[i]
        hp = i > 0 and s[i - 1] == c
        r = rng.random()
        if r < e * 0.4:
            out.append(rng.choice([b for b in "ACGT" if b != c]))
        elif r < e * (0.75 + (0.5 if hp else 0)):
            pass
        elif r < e * (1.0 + (0.5 if hp else 0)):
            out.append(c)
            out.append(rng.choice("ACGT"))
        else:
            out.append(c)
        i += 1
    return "".join(out)


def gamma_poisson(mean):
    lam = rng.gammavariate(2.0, mean / 2.0)  # read counts vary more than a Poisson count
    if lam > 700:  # exp(-lam) would be 0.0 and the loop below would never end
        return max(0, round(rng.gauss(lam, lam ** 0.5)))
    k, p, L = 0, 1.0, pow(2.718281828, -lam)
    while True:
        p *= rng.random()
        if p < L:
            return k
        k += 1


hard = []
if hard_path:
    with open(hard_path) as fh:
        rows = [x.strip() for x in fh if x.strip()]
    if not all(x.isdecimal() and int(x) < len(lib) for x in rows):
        sys.exit(f"{hard_path} must hold one row number of {lib_csv} per line (0 to {len(lib) - 1})")
    hard = [int(x) for x in rows]
elif len(lib) <= 5000:
    import edlib
    close = set()
    for i in range(len(lib)):
        for j in range(i + 1, len(lib)):
            if abs(len(lib[i]) - len(lib[j])) <= 3 and \
                    edlib.align(lib[i], lib[j], mode="NW", task="distance", k=3)["editDistance"] >= 0:
                close.update((i, j))
    hard = sorted(close)
else:
    print("more than 5000 variants: hard variants are not searched, give a hard_variants file to simulate them")

# variants that receive barcodes (the others are dropouts)
present = list(range(len(lib)))
if dropout > 0:
    gone = set(rng.sample(present, int(dropout * len(lib))))
    present = [i for i in present if i not in gone]
    hard = [i for i in hard if i not in gone]

truth, reads = [], []
used = set()
for b in range(n_bc):
    while True:
        bits = "".join(rng.choice("01") for _ in range(30))
        if bits not in used:
            used.add(bits)
            break
    var = rng.choice(hard) if (hard and b < 100) else rng.choice(present)
    collision = b >= n_bc - 20 and len(present) > 1
    var2 = rng.choice(present) if collision else None
    while collision and var2 == var:  # the second variant differs from the first
        var2 = rng.choice(present)
    n = gamma_poisson(mean_reads)
    truth.append({"barcode": bits, "variant_idx": var, "variant2_idx": "" if var2 is None else var2,
                  "n_reads_simulated": n, "hard": b < 100 and bool(hard), "collision": collision})
    for r in range(n):
        v = var2 if (collision and rng.random() < 0.4) else var
        rb = bits
        if rng.random() < bitflip:
            j = rng.randrange(30)
            rb = bits[:j] + ('1' if bits[j] == '0' else '0') + bits[j + 1:]
        s = construct(rb, inserts[v])
        s = s[rng.randrange(0, 30): len(s) - rng.randrange(0, 30)]
        s = mutate(s, rng.uniform(0.01, 0.08))
        if rng.random() < 0.5:
            s = revcomp(s)
        reads.append(s)

n_junk = int(0.08 * len(reads))
for _ in range(n_junk):
    if rng.random() < 0.5:
        reads.append("".join(rng.choice("ACGT") for _ in range(rng.randrange(4400, 5000))))
    else:
        s = construct("".join(rng.choice("01") for _ in range(30)), inserts[rng.randrange(len(lib))])
        reads.append(mutate(s[: rng.randrange(1000, 4000)], 0.05))
rng.shuffle(reads)

runs = ["run1", "run2", "run3"]
for run in runs:
    os.makedirs(os.path.join(out, "fastq", run), exist_ok=True)
handles = {(r, k): gzip.open(os.path.join(out, "fastq", r, f"part_{k}.fastq.gz"), "wt") for r in runs for k in range(2)}
for i, s in enumerate(reads):
    r, k = runs[i % 3], (i // 3) % 2
    q = "".join(chr(33 + rng.randrange(8, 30)) for _ in s)
    handles[(r, k)].write(f"@read{i:07d}\tqs:f:15.2\tst:Z:2026-01-01T00:00:00\tRG:Z:x\n{s}\n+\n{q}\n")
for h in handles.values():
    h.close()
pd.DataFrame(truth).to_csv(os.path.join(out, "truth.tsv"), sep="\t", index=False)
print(f"{n_bc} barcodes, {len(reads) - n_junk} plasmid reads, {n_junk} junk reads")
