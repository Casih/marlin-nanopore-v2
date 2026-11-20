"""Test whether collisions come from misread barcodes that leak reads between groups.

usage: python scripts/neighbour_leakage.py <out_dir>/final/barcode_variant_map.tsv

Hypothesis: a read whose barcode is misread at ONE bit lands in the group of the barcode
1 bit away and brings its own, unrelated variant with it. Correction merges the barcode that
the read lands on into the true one when that barcode has about half as many reads or fewer
(merge_ratio) and the calls of the two agree (require_variant_match). When the read lands on
a real barcode with an unrelated variant, the calls disagree, no merge happens, and that
barcode shows a foreign variant.

Prediction: for a barcode X flagged `possible_collision` whose alternative variant is A,
there should EXIST a barcode 1 bit away from X whose call is A. By chance this is rare. The
script reports a shuffled control for comparison.

The row `unflagged, runner up variant` is the same test on the unflagged barcodes and their
runner up variant. One leaked read does not raise `possible_collision` but can make the
foreign variant the runner up, so this row rises with leakage too and is not a chance level.

A hit does not show where the reads came from. When X itself carries two variants, misread
reads of its second variant can form a main tier barcode 1 bit away whose call is A. This
takes several misreads at the same bit, so it shows on barcodes with hundreds of reads. The
barcode 1 bit away then has far fewer reads than X (n_reads in the map). A barcode that
leaks reads into X has more.
"""
import random
import sys

import pandas as pd

if len(sys.argv) != 2 or sys.argv[1].startswith("-"):
    sys.exit(__doc__)

# the barcode and the three ID columns are text
TEXT_COLS = {"barcode": str, "variant_id": str, "runner_up_id": str, "alt_id": str}
NEEDED = ("barcode", "variant_idx", "runner_up_idx", "alt_idx", "tier", "flags")
m = pd.read_csv(sys.argv[1], sep="\t", dtype=TEXT_COLS)
lacking = [c for c in NEEDED if c not in m.columns]
if lacking:
    sys.exit(f"{sys.argv[1]} has no column {', '.join(lacking)}: it is not a barcode_variant_map.tsv")
m = m[m["tier"] == "main"].copy()
m["flags"] = m["flags"].fillna("")
call = {}
for b, v in zip(m["barcode"], m["variant_idx"]):
    if isinstance(b, str) and pd.notna(v):
        call[b] = int(v)
if not call:
    sys.exit("no main tier barcode")
print(f"main tier barcodes indexed: {len(call):,}")

nbits = len(next(iter(call)))


def neighbour_calls(b):
    out = set()
    for i in range(nbits):
        nb = b[:i] + ("0" if b[i] == "1" else "1") + b[i + 1:]
        q = call.get(nb)
        if q is not None:
            out.add(q)
    return out


def rate(df, altcol, label, shuffle=False):
    sub = df.dropna(subset=[altcol])
    sub = sub[sub["barcode"].notna()]
    alts = list(sub[altcol].astype(int))
    if shuffle:
        # every barcode is tested with the alternative variant of another barcode
        random.seed(0)
        order = list(range(len(alts)))
        random.shuffle(order)
        source = dict(zip(order, order[1:] + order[:1]))
        alts = [alts[source[i]] for i in range(len(alts))]
    hit = n = 0
    for b, a in zip(sub["barcode"], alts):
        n += 1
        if a in neighbour_calls(b):
            hit += 1
    if n >= (2 if shuffle else 1):
        print(f"{label:<52} {hit:>7,} / {n:>7,} = {hit/n:6.2%}")
    else:
        print(f"{label:<52} too few barcodes ({n})")
    return hit, n


col = m[m["flags"].str.contains("possible_collision")]
clean = m[m["flags"] == ""]

print("\nalternative variant is also the call of a barcode 1 bit away:")
rate(col, "alt_idx", "flagged possible_collision (observed)")
rate(col, "alt_idx", "flagged possible_collision (shuffled control)", shuffle=True)
rate(clean, "runner_up_idx", "unflagged, runner up variant")

# do flagged barcodes simply have more barcodes 1 bit away?
for df, lab in ((col, "collision"), (clean, "unflagged")):
    s = df["barcode"].dropna()
    k = sum(sum(1 for i in range(nbits) if (b[:i] + ("0" if b[i] == "1" else "1") + b[i+1:]) in call) for b in s)
    mean = f"{k/len(s):.2f}" if len(s) else "too few barcodes (0)"
    print(f"mean barcodes present 1 bit away, {lab:<10}: {mean}")
