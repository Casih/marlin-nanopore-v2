"""Characterise barcodes flagged `possible_collision` to tell the likely causes apart.

usage: python scripts/diagnose_collisions.py <out_dir>/final/barcode_variant_map.tsv library.csv

Compares the main tier barcodes that carry the flag with the unflagged ones on:
  * purity          share of scored reads whose own best match is the call.
  * n_raw_barcodes  how many observed barcodes were merged into this one.
                    Higher than in unflagged barcodes: merging creates the collisions.
  * n_reads_scored  read depth. Collisions concentrated at high depth point to a real mixture
                    (enough reads to see the minor plasmid) and away from noise.
Main tier barcodes that carry only other flags belong to neither group.

For the barcodes that carry the flag it also reports:
  * alt_frac        share of scored reads that support the alternative variant (alt_idx).
                    Near 0.5: two plasmids share the barcode in equal amounts.
                    Low: a minor contaminant, or reads that belong to another barcode.
  * edit distance between the called variant and the alternative variant, divided by the
                    length of the longer of the two.
                    Small: two similar library variants compete, which is no real collision.
                    Large: two different inserts.
"""
import statistics
import sys

import edlib
import pandas as pd

from common import read_library

if len(sys.argv) != 3:
    sys.exit(f"diagnose_collisions.py takes 2 arguments, {len(sys.argv) - 1} given\n\n{__doc__}")

# the columns of the map that are used here
MAP_COLS = ("n_reads_scored", "n_raw_barcodes", "variant_idx", "variant_len", "purity", "alt_idx", "alt_frac",
            "tier", "flags")
# the barcode and the three ID columns are text
TEXT_COLS = {"barcode": str, "variant_id": str, "runner_up_id": str, "alt_id": str}
m = pd.read_csv(sys.argv[1], sep="\t", dtype=TEXT_COLS)
lacking = [c for c in MAP_COLS if c not in m.columns]
if lacking:
    sys.exit(f"{sys.argv[1]} has no column {', '.join(lacking)}")
_, seqs, _ = read_library(sys.argv[2])

m = m[m["tier"] == "main"].copy()
if not len(m):
    sys.exit(f"no main tier barcode in {sys.argv[1]}")
# row variant_idx of the library the run used is variant_len nt long
if (m[["variant_idx", "alt_idx"]].max().max() >= len(seqs)
        or any(len(seqs[int(i)]) != n for i, n in zip(m["variant_idx"], m["variant_len"]))):
    sys.exit(f"{sys.argv[2]} is not the library the run used: its rows do not match variant_idx and variant_len "
             f"in {sys.argv[1]}")
m["flags"] = m["flags"].fillna("")
col = m[m["flags"].str.contains("possible_collision")]
clean = m[m["flags"] == ""]
print(f"main tier: {len(m):,}   flagged possible_collision: {len(col):,}   unflagged: {len(clean):,}\n")


def q(s, label):
    s = pd.to_numeric(s, errors="coerce").dropna()
    if not len(s):
        return f"{label:>22}: n/a"
    return (f"{label:>22}: median {s.median():>8.3f}   "
            f"quartiles {s.quantile(.25):>7.3f} / {s.quantile(.75):>7.3f}   mean {s.mean():>8.3f}")


print(q(col["alt_frac"], "alt_frac (collision)"))
print(q(col["purity"], "purity (collision)"))
print(q(clean["purity"], "purity (unflagged)"))
print()
print(q(col["n_raw_barcodes"], "n_raw_bc (collision)"))
print(q(clean["n_raw_barcodes"], "n_raw_bc (unflagged)"))
print()
print(q(col["n_reads_scored"], "depth (collision)"))
print(q(clean["n_reads_scored"], "depth (unflagged)"))

# distance between the called variant and the alternative variant
d = []
for _, r in col.dropna(subset=["variant_idx", "alt_idx"]).iterrows():
    a, b = int(r["variant_idx"]), int(r["alt_idx"])
    if a == b:
        continue
    x, y = seqs[a], seqs[b]
    e = edlib.align(x, y, mode="NW", task="distance")["editDistance"]
    d.append(e / max(len(x), len(y)))
if d:
    print(f"\ncalled variant vs alternative variant, normalised edit distance (n={len(d)}):")
    print(f"  median {statistics.median(d):.3f}   "
          f"share within 10% of each other: {sum(x <= 0.10 for x in d)/len(d):.1%}   "
          f"share essentially unrelated (>40%): {sum(x > 0.40 for x in d)/len(d):.1%}")

# alt_frac histogram. A bin includes its lower edge. alt_frac has three decimals and is compared
# in thousandths, so a value on an edge is counted once.
af = pd.to_numeric(col["alt_frac"], errors="coerce").dropna()
if len(af):
    print("\nalt_frac distribution (flagged possible_collision):")
    k = (af * 1000).round().astype(int)
    edges = [0, 200, 300, 400, 450, 500, 1001]
    for lo, hi in zip(edges, edges[1:]):
        print(f"  {lo / 1000:.2f}-{min(hi, 1000) / 1000:.2f}: {((k >= lo) & (k < hi)).sum():>7,}")
