"""Read count ratios of barcode pairs that are 1 bit apart and BOTH survived correction.

usage: python scripts/neighbour_pairs.py <out_dir>/final/barcode_variant_map.tsv [--main-only] [--merge-ratio R]

--main-only:      use main tier barcodes only (default: every tier).
--merge-ratio R:  the merge_ratio of the config (default: 2).

Why the ratio matters. Correction merges a barcode (the child) into a barcode 1 bit away
(the parent) when
    count(parent) >= merge_ratio * count(child) - 1        (the count rule)
UNLESS the two have different calls (require_variant_match; two calls within
variant_merge_tolerance edits of each other count as the same). Then the merge is refused.
A pair that survived got there in one of two ways, and they mean opposite things:

  COUNT RULE NOT MET   the counts were too close to tell which is the parent.
                       Both are probably real barcodes. Little read leakage.

  COUNT RULE MET       the merge was REFUSED because the calls disagree.
                       One read next to a barcode with 500 reads is the typical
                       shape of a misread barcode that could not be corrected
                       because it landed on another real barcode.

With merge_ratio 2 the rule is met from a ratio of 2 on, and also by 1 against 1, 3 against 2,
5 against 3 reads and so on.

The script reports the distribution of the ratio, split by whether the two calls agree. Two
calls agree when the two barcodes have the same variant_idx; variant_merge_tolerance is not
applied. The script calls a pair balanced when the ratio is below 2 and lopsided from 2 on,
and it counts the pairs that meet the count rule on n_reads of the map.

Correction used the read count and the quick call of each observed barcode (n_reads and
quick_variant_idx in groups/barcode_clusters.tsv.gz). In the map, n_reads also holds the reads
of the barcodes that were merged into a barcode, and the call is the final one. The count of
the pairs that meet the rule is therefore exact only for pairs in which both barcodes have
n_raw_barcodes = 1. Any other pair can meet the rule on n_reads although no merge was refused,
and it can fail the rule although a merge was refused.
"""
import argparse

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("map_tsv")
ap.add_argument("--main-only", action="store_true")
ap.add_argument("--merge-ratio", type=float, default=2, metavar="R")
a = ap.parse_args()

# the barcode and the three ID columns are text
TEXT_COLS = {"barcode": str, "variant_id": str, "runner_up_id": str, "alt_id": str}
m = pd.read_csv(a.map_tsv, sep="\t", dtype=TEXT_COLS)
missing = [c for c in ("barcode", "n_reads", "variant_idx", "tier") if c not in m.columns]
if missing:
    raise SystemExit(f"{a.map_tsv} is not a barcode_variant_map.tsv: no column {', '.join(missing)}")
if a.main_only:
    m = m[m["tier"] == "main"]
m = m[m["barcode"].notna()].reset_index(drop=True)
if m.empty:
    raise SystemExit("no main tier barcode in the map" if a.main_only else "the map holds no barcode")
NB = len(m["barcode"].iloc[0])
if NB > 64:
    raise SystemExit(f"the barcodes have {NB} bits: this script stores a barcode as one number "
                     "and takes at most 64 bits")
print(f"barcodes considered: {len(m):,}  (tiers: {m['tier'].value_counts().to_dict()})")

codes = np.array([int(s, 2) for s in m["barcode"]], dtype=np.uint64)
pos = {c: i for i, c in enumerate(codes)}
reads = pd.to_numeric(m["n_reads"], errors="coerce").fillna(0).values
call = pd.to_numeric(m["variant_idx"], errors="coerce").values

order = np.argsort(codes); csort = codes[order]
pairs = []
for b in range(NB):
    mask = np.uint64(1 << b)
    flip = codes ^ mask
    idx = np.searchsorted(csort, flip)
    np.clip(idx, 0, len(csort) - 1, out=idx)
    hit = csort[idx] == flip
    for i in np.nonzero(hit)[0]:
        j = pos[int(flip[i])]
        if i < j:
            pairs.append((i, j))
print(f"pairs 1 bit apart that both survived correction: {len(pairs):,}")
if not pairs:
    print("no two barcodes are 1 bit apart, so there is nothing to compare")
    raise SystemExit(0)

hi = np.array([max(reads[i], reads[j]) for i, j in pairs])
lo = np.array([min(reads[i], reads[j]) for i, j in pairs])
ratio = np.where(lo > 0, hi / np.maximum(lo, 1), np.inf)
has_call = np.array([(not np.isnan(call[i])) and (not np.isnan(call[j])) for i, j in pairs])
same_call = has_call & np.array([call[i] == call[j] for i, j in pairs])
differ = has_call & ~same_call

print(f"\nread counts: larger member median {np.median(hi):.0f}, smaller member median {np.median(lo):.0f}")
print(f"smaller member has exactly 1 read: {(lo == 1).sum():,} pairs ({(lo==1).mean():.1%})")

print("\nratio (reads of the larger member / reads of the smaller member):")
bins = [(1, 1.5, "1.0-1.5  near equal"), (1.5, 2, "1.5-2    balanced"),
        (2, 5, "2-5      lopsided"), (5, 20, "5-20     very lopsided"),
        (20, 1e9, ">=20     extreme")]
print(f"{'ratio band':<22} {'pairs':>9} {'%':>7} {'same call':>14}")
for lo_b, hi_b, lab in bins:
    sel = (ratio >= lo_b) & (ratio < hi_b)
    n = sel.sum()
    sp = f"{same_call[sel].mean():.1%}" if n else "-"
    print(f"{lab:<22} {n:>9,} {n/len(pairs):>7.1%} {sp:>14}")

print(f"\nmedian ratio: {np.median(ratio):.2f}")
print(f"pairs where the two calls AGREE:     {same_call.sum():,} ({same_call.mean():.1%})")
print(f"pairs where the two calls DISAGREE:  {differ.sum():,} ({differ.mean():.1%})")
print(f"pairs with a barcode without a call: {(~has_call).sum():,} ({(~has_call).mean():.1%})")

lop = ratio >= 2
met = hi >= a.merge_ratio * lo - 1
print("\ninterpretation:")
print(f"balanced pairs (ratio <2): {(~lop).sum():,}")
print(f"lopsided pairs (ratio>=2): {lop.sum():,}")
if lop.sum():
    print(f"   of the lopsided, the smaller member has exactly 1 read in {(lo[lop] == 1).mean():.1%}")
print("pairs that meet the count rule on n_reads of the map "
      f"(larger member >= {a.merge_ratio:g} * smaller member - 1): {met.sum():,}")
if met.sum():
    print(f"   of these, the calls disagree in {differ[met].mean():.1%}")
print("\nA large share of lopsided pairs whose smaller member has 1 read = misread barcodes that")
print("landed on real barcodes. A mostly balanced distribution = pairs of distinct real barcodes.")

# how many reads are at stake; a barcode that is the smaller member of two pairs counts once
small = {i if reads[i] < reads[j] else j for (i, j), lopsided in zip(pairs, lop) if lopsided}
at_risk = sum(reads[k] for k in small)
tot = reads.sum()
print(f"\nreads in the smaller members of lopsided pairs: {at_risk:,.0f} of {tot:,.0f} "
      f"reads of the barcodes considered ({at_risk/tot:.3%})")
