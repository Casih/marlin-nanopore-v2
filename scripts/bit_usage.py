"""Bit usage, and depletion of pairs of adjacent bits.

usage: python scripts/bit_usage.py <out_dir>/final/barcode_variant_map.tsv [min_reads]

Uses the main tier barcodes with at least min_reads scored reads (default 3) and reports:
  * how often each bit is ON. A bit outside 0.42 to 0.58 is marked low or high.
  * for every pair of adjacent bits, how often both are ON, next to the value expected if the
    two bits were independent (the product of their two ON frequencies). A pair below 0.6 of
    its expected value is marked DEPLETED.

Two adjacent bits can form a restriction site across their junction. In the example graph
BIT21ON followed by BIT22ON forms a ScaI site. If the plasmid is linearised with ScaI, a
plasmid that carries this pair is cut a second time, at the junction. Neither piece reaches
min_readlength, so the length filter removes both, and barcodes with this ON/ON pair are
missing from the map. The pair then has an obs/exp far below 1 while the other pairs stay
near 1.

Bits i and i+1 are taken as adjacent; the graph is not read. In the example graph SPACER1 lies
between bits 14 and 15, so that pair shares no junction. Only the ON/ON state of a pair is
tested. Section 3 of the notebook reads the graph and tests every pair of linked bit segments,
ON or OFF.
"""
import sys

import pandas as pd

if len(sys.argv) not in (2, 3) or sys.argv[1] in ("-h", "--help"):
    sys.exit(f"bit_usage.py takes 1 or 2 arguments, {len(sys.argv) - 1} given\n\n{__doc__}")
path = sys.argv[1]
min_reads = int(sys.argv[2]) if len(sys.argv) > 2 else 3

# the barcode and the three ID columns are text
TEXT_COLS = {"barcode": str, "variant_id": str, "runner_up_id": str, "alt_id": str}
df = pd.read_csv(path, sep="\t", dtype=TEXT_COLS)
missing = [c for c in ("barcode", "n_reads_scored", "tier") if c not in df.columns]
if missing:
    sys.exit(f"{path} is not a barcode_variant_map.tsv: it has no column {', '.join(missing)}")
df = df[(df["tier"] == "main") & (df["n_reads_scored"] >= min_reads)]
bc = df["barcode"].dropna()
n = len(bc)
if n == 0:
    sys.exit(f"no main tier barcode with at least {min_reads} scored reads")
nbits = len(bc.iloc[0])
bits = pd.DataFrame({i: bc.str[i].astype(int) for i in range(nbits)})

print(f"main tier barcodes with at least {min_reads} scored reads: {n}\n")
print("bit  P(ON)")
for i in range(nbits):
    p = bits[i].mean()
    mark = "  low" if p < 0.42 else ("  high" if p > 0.58 else "")
    print(f"{i:>3}  {p:.3f}{mark}")

print("\nadjacent pair   P(ON,ON)  expected  obs/exp")
tested = []
for i in range(nbits - 1):
    obs = ((bits[i] == 1) & (bits[i + 1] == 1)).mean()
    exp = bits[i].mean() * bits[i + 1].mean()
    if not exp:
        print(f"{i:>2} & {i+1:<2}        {obs:.4f}    {exp:.4f}    n/a    a bit of the pair is never ON")
        continue
    ratio = obs / exp
    tested.append((ratio, i))
    flag = "  DEPLETED" if ratio < 0.6 else ""
    print(f"{i:>2} & {i+1:<2}        {obs:.4f}    {exp:.4f}    {ratio:.3f}{flag}")

if tested:
    ratio, i = min(tested)
    print(f"\nmost depleted adjacent pair: bits {i} & {i+1}, obs/exp = {ratio:.3f}")
else:
    print("\nno pair could be tested: every pair has a bit that is never ON")
