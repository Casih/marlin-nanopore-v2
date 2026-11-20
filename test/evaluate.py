"""Compare the calls of the pipeline with the truth table of the simulation.

usage: evaluate.py truth.tsv barcode_variant_map.tsv [config.yaml]

variant_summary.tsv and qc_summary.tsv are read from the folder of the map. config.yaml is the config
that the pipeline ran with. It is optional, and the last two points below are tested only with it.

Prints how many simulated barcodes were called correctly in the main and in the low_depth tier,
and how many of the barcodes that carry two variants were flagged. The last line is `TEST PASSED`
or `TEST FAILED: <reason>`, and the exit status is 1 after a failure. The test fails when
  * no simulated barcode is reported in the main tier
  * fewer than 99.5 % of the main tier barcodes that carry a single variant are called correctly
  * fewer than half of the main tier barcodes that carry two variants are flagged, or none of them
    has the flag low_purity, or none has the flag possible_collision
  * more than 10 % of the main tier barcodes that carry a single variant are flagged
  * fewer than 90 % of the simulated reads are scored under their own barcode in a row with a call
  * more than 5 % of the reported barcodes were not simulated
  * a barcode is reported in more than one row
  * the median of median_len_offset is 1 nt or more away from 0 among the main tier barcodes with a
    variant of at most 50 nt (not tested with fewer than 20 such barcodes; longer variants are left
    out because the simulated reads lose more bases than they gain)
  * the median of median_norm_dist is above 0.065 among the main tier barcodes that carry a single
    variant (the simulated reads have 1 to 8 % errors, so a good call lies near 0.045)
  * a count of variant_summary.tsv is not the number of such barcodes in the map
  * the read funnel of qc_summary.tsv and the map hold different numbers of reads with a full barcode
  * a barcode with a call is in the main tier with fewer than min_reads scored reads, or in the
    low_depth tier with min_reads or more
  * an ID or the variant_len of a row is not that of the library row named by its index column
"""
import os
import sys

import pandas as pd
import yaml

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from common import read_library  # noqa: E402

TRUTH_COLS = ("barcode", "variant_idx", "variant2_idx", "n_reads_simulated", "hard", "collision")
# the columns of the map that are used here
MAP_COLS = ("barcode", "n_reads", "n_reads_scored", "variant_idx", "variant_id", "variant_len", "runner_up_idx",
            "runner_up_id", "alt_idx", "alt_id", "median_norm_dist", "median_len_offset", "tier", "flags")
SUMMARY_COLS = ("variant_idx", "n_barcodes_main", "n_barcodes_main_unflagged", "n_barcodes_low_depth")
SHORT_NT = 50  # the insert length is tested on variants of at most this length
MAX_NORM_DIST = 0.065  # limit for the median of median_norm_dist; simulate_reads.py draws 1 to 8 % errors per read

if len(sys.argv) not in (3, 4):
    sys.exit(f"evaluate.py takes 2 or 3 arguments, {len(sys.argv) - 1} given\n\n{__doc__}")
truth_path, map_path = sys.argv[1:3]
summary_path = os.path.join(os.path.dirname(map_path), "variant_summary.tsv")
qc_path = os.path.join(os.path.dirname(map_path), "qc_summary.tsv")
truth = pd.read_csv(truth_path, sep="\t", dtype={"barcode": str})
# barcodes and IDs are text; only an empty field is a missing value
calls = pd.read_csv(map_path, sep="\t", keep_default_na=False, na_values=[""],
                    dtype=dict.fromkeys(["barcode", "variant_id", "runner_up_id", "alt_id"], str))
summary = pd.read_csv(summary_path, sep="\t", dtype={"variant_id": str}, keep_default_na=False)
for path, table, needed in ((truth_path, truth, TRUTH_COLS), (map_path, calls, MAP_COLS),
                            (summary_path, summary, SUMMARY_COLS)):
    lacking = [c for c in needed if c not in table.columns]
    if lacking:
        print(f"TEST FAILED: {path} has no column {', '.join(lacking)}")
        sys.exit(1)

truth = truth[truth.n_reads_simulated > 0]
n_twice = int(calls.barcode.duplicated().sum())
m = truth.merge(calls.drop_duplicates("barcode"), on="barcode", how="left", suffixes=("_true", ""))
correct = m.variant_idx == m.variant_idx_true
flags = m["flags"].fillna("").str.split(",")
flagged = m["flags"].fillna("") != ""
n_extra = len(set(calls.barcode) - set(truth.barcode))


def share(k, n):
    return f"{k / n:.4f}" if n else "n/a"


print(f"simulated barcodes with at least 1 read: {len(truth)}; reported barcodes: {len(calls)}; "
      f"reported but not simulated: {n_extra}")
for tier in ("main", "low_depth"):
    x = (m.tier == tier) & ~m.collision
    print(f"{tier:9s} tier, barcodes with a single variant: {x.sum():5d}  "
          f"correct call: {share((x & correct).sum(), x.sum())}  wrong: {(x & ~correct).sum()}")
    h = x & m.hard
    if h.any():
        print("   of these hard (first 100 barcodes, on variants with another variant within 3 edits): "
              f"{h.sum()}, correct call: {share((h & correct).sum(), h.sum())}")
    print(f"   flagged: {(x & flagged).sum()} (flagged and correct: {(x & flagged & correct).sum()}, "
          f"not flagged and wrong: {(x & ~flagged & ~correct).sum()})")
main = m.tier == "main"
single, double = main & ~m.collision, main & m.collision
n_single, n_correct = int(single.sum()), int((single & correct).sum())
n_single_flagged = int((single & flagged).sum())
n_double, n_flagged = int(double.sum()), int((double & flagged).sum())
one_of_two = correct | (m.variant_idx == m.variant2_idx)
print(f"main      tier, barcodes with two variants: {n_double}; flagged: {n_flagged}; "
      f"called one of the two variants: {(double & one_of_two).sum()}")
norm_dist = m.median_norm_dist[single].median()
if n_single:
    print(f"main      tier, barcodes with a single variant: median of median_norm_dist: {norm_dist:.4f}")
short = main & (m.variant_len <= SHORT_NT)
n_short, offset = int(short.sum()), m.median_len_offset[short].median()
print(f"main      tier, barcodes with a variant of at most {SHORT_NT} nt: {n_short}"
      + (f"; median of median_len_offset: {offset:+.2f}" if n_short else ""))
lost = m.n_reads_simulated[m.tier.isna()]
print(f"simulated barcodes not reported: {len(lost)}"
      + (f" (their simulated reads: mean {lost.mean():.1f}, max {lost.max()})" if len(lost) else ""))
called = m.variant_idx.notna()
print(f"simulated barcodes reported without a call: {(m.tier.notna() & ~called).sum()}")
n_sim, n_found = int(m.n_reads_simulated.sum()), int(m.n_reads_scored[called].sum())
print(f"simulated reads: {n_sim}; scored under their own barcode in a row with a call: {n_found}")

reasons = []
if not main.any():
    reasons.append("no simulated barcode is reported in the main tier")
if 1000 * n_correct < 995 * n_single:
    reasons.append(f"only {n_correct} of the {n_single} main tier barcodes that carry a single variant are "
                   "called correctly (99.5 % needed)")
if 2 * n_flagged < n_double:
    reasons.append(f"only {n_flagged} of the {n_double} main tier barcodes that carry two variants are "
                   "flagged (half needed)")
for flag in ("low_purity", "possible_collision"):
    if n_double and not (double & flags.map(lambda f: flag in f)).any():
        reasons.append(f"none of the {n_double} main tier barcodes that carry two variants has the flag {flag}")
if 10 * n_single_flagged > n_single:
    reasons.append(f"{n_single_flagged} of the {n_single} main tier barcodes that carry a single variant are "
                   "flagged (at most 10 % allowed)")
if 10 * n_found < 9 * n_sim:
    reasons.append(f"only {n_found} of the {n_sim} simulated reads are scored under their own barcode in a row "
                   "with a call (90 % needed)")
if 20 * n_extra > len(calls):
    reasons.append(f"{n_extra} of the {len(calls)} reported barcodes were not simulated (at most 5 % allowed)")
if n_twice:
    reasons.append(f"{n_twice} rows of the map repeat the barcode of an earlier row")
if n_short >= 20 and abs(offset) >= 1:
    reasons.append(f"the median of median_len_offset is {offset:+.2f} among the main tier barcodes with a variant "
                   f"of at most {SHORT_NT} nt (it must be less than 1 nt away from 0)")
if n_single and norm_dist > MAX_NORM_DIST:
    reasons.append(f"the median of median_norm_dist is {norm_dist:.4f} among the main tier barcodes that carry a "
                   f"single variant (at most {MAX_NORM_DIST} allowed)")

# the other final tables against the map
in_main, in_low = calls[calls.tier == "main"], calls[calls.tier == "low_depth"]
for col, rows in (("n_barcodes_main", in_main), ("n_barcodes_main_unflagged", in_main[in_main["flags"].isna()]),
                  ("n_barcodes_low_depth", in_low)):
    counted = rows.groupby("variant_idx").size().reindex(summary.variant_idx, fill_value=0)
    n_bad = int((counted.to_numpy() != summary[col].to_numpy()).sum())
    if n_bad:
        reasons.append(f"{n_bad} values of {col} in variant_summary.tsv are not the number of such barcodes in the map")
with open(qc_path) as fh:
    funnel = {f[0]: int(float(f[-1])) for f in (line.rstrip("\n").split("\t") for line in fh)
              if f[0].startswith("status_")}  # the last column is all_runs
n_full = funnel.get("status_ok", 0) + funnel.get("status_no_insert", 0)
if n_full != calls.n_reads.sum():
    reasons.append(f"the read funnel of qc_summary.tsv counts {n_full} reads with a full barcode, "
                   f"the map holds {calls.n_reads.sum()}")

# the tier against min_reads, and the map against the library
if len(sys.argv) == 4:
    with open(sys.argv[3]) as fh:
        config = yaml.safe_load(fh)
    has_call = calls.variant_idx.notna()
    tier = (calls.n_reads_scored >= config["min_reads"]).map({True: "main", False: "low_depth"})
    n_bad = int((calls.tier != tier.where(has_call, "no_variant")).sum())
    if n_bad:
        reasons.append(f"{n_bad} barcodes are in the wrong tier for their number of scored reads "
                       f"(min_reads {config['min_reads']})")
    _, lib_seqs, lib_ids = read_library(config["library"])
    for idx_col, id_col in (("variant_idx", "variant_id"), ("runner_up_idx", "runner_up_id"), ("alt_idx", "alt_id")):
        idx = calls[idx_col].dropna().astype(int)
        if not idx.between(0, len(lib_ids) - 1).all():
            reasons.append(f"{idx_col} holds row numbers that are not in the library")
            continue
        # an empty ID of the library is an empty field of the map
        n_bad = int((calls[id_col].reindex(idx.index).fillna("") != idx.map(lambda i: lib_ids[i])).sum()
                    + calls[id_col][calls[idx_col].isna()].notna().sum())
        if n_bad:
            reasons.append(f"{n_bad} values of {id_col} are not the library ID of row {idx_col}")
        if idx_col == "variant_idx":
            n_bad = int((calls.variant_len.reindex(idx.index) != idx.map(lambda i: len(lib_seqs[i]))).sum())
            if n_bad:
                reasons.append(f"{n_bad} values of variant_len are not the length of the library sequence")
if reasons:
    print("TEST FAILED: " + "; ".join(reasons))
    sys.exit(1)
print("TEST PASSED")
