"""Combine shard results and write the final tables, QC summary and plots.

usage: report.py library.csv correction_stats.tsv out_dir n_filter_stats n_parse_stats n_shards \
                 filter_stats... parse_stats... shard_results...

Written to out_dir:
  barcode_variant_map.tsv  one row per corrected barcode: the call and its QC metrics
  variant_summary.tsv      one row per library variant: the number of barcodes that carry it
  qc_summary.tsv           read funnel, barcode correction, tiers, flags, library coverage, insert length offset
  qc_plots.png             read length, reads per barcode, purity, barcodes per variant
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from common import read_library

lib_csv, corr_stats, out_dir = sys.argv[1:4]
nf, np_, ns = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rest = sys.argv[7:]
fstats, pstats, shards = rest[:nf], rest[nf:nf + np_], rest[nf + np_:nf + np_ + ns]
os.makedirs(out_dir, exist_ok=True)

TEXT_COLS = ["barcode", "variant_id", "runner_up_id", "alt_id", "flags"]
IDX_COLS = ["variant_idx", "runner_up_idx", "alt_idx"]

# barcodes, IDs and flags stay text, also when no barcode has a flag; only an empty field is a missing value,
# so an ID such as NA is kept
tables = [pd.read_csv(p, sep="\t", dtype=dict.fromkeys(TEXT_COLS, str), keep_default_na=False, na_values=[""])
          for p in shards]
# a shard file without rows carries no column types; it is left out so that numeric columns stay numeric
res = pd.concat([t for t in tables if len(t)] or tables[:1], ignore_index=True)
# index columns and variant_len are written as integers, empty when missing
res = res.astype(dict.fromkeys(IDX_COLS + ["variant_len"], "Int64"))
res = res.sort_values(["tier", "n_reads_scored"], ascending=[True, False])
res.to_csv(os.path.join(out_dir, "barcode_variant_map.tsv"), sep="\t", index=False)

lib, _, lib_ids = read_library(lib_csv)
main = res[res["tier"] == "main"]
clean = main[main["flags"].fillna("") == ""]
per_variant = pd.DataFrame({
    "variant_idx": range(len(lib)),
    "variant_id": lib_ids,
    "n_barcodes_main": main.groupby("variant_idx").size().reindex(range(len(lib)), fill_value=0).values,
    "n_barcodes_main_unflagged": clean.groupby("variant_idx").size().reindex(range(len(lib)), fill_value=0).values,
    "n_barcodes_low_depth": res[res["tier"] == "low_depth"].groupby("variant_idx").size()
                             .reindex(range(len(lib)), fill_value=0).values,
})
per_variant.to_csv(os.path.join(out_dir, "variant_summary.tsv"), sep="\t", index=False)

# ---- QC funnel
# run names stay text, so a run called 007 or NA keeps its name and its reads
st = pd.concat([pd.read_csv(p, sep="\t", dtype={"run": str}, keep_default_na=False) for p in fstats + pstats],
               ignore_index=True)
lenbins = st[st["metric"].str.startswith("lenbin_")]
funnel = st[~st["metric"].str.startswith("lenbin_")].groupby(["run", "metric"])["value"].sum().unstack(0)
order = ["reads_basecalled", "too_short", "too_long", "length_pass", "status_no_alignment", "status_low_identity",
         "status_incomplete_barcode", "status_mixed_orientation", "status_no_insert", "status_ok"]
funnel = funnel.reindex([m for m in order if m in funnel.index])
funnel["all_runs"] = funnel.sum(axis=1)

n_covered = (per_variant["n_barcodes_main"] > 0).sum()
n_covered_unflagged = (per_variant["n_barcodes_main_unflagged"] > 0).sum()
lines = ["# Read funnel (per run)", funnel.to_csv(sep="\t"),
         "# Barcode correction", open(corr_stats).read(),
         "# Barcodes by tier", res["tier"].value_counts().to_csv(sep="\t"),
         "# Flags among main-tier barcodes",
         main["flags"].fillna("").str.split(",").explode().replace("", "none").value_counts().to_csv(sep="\t"),
         "# Library coverage",
         f"variants_with_>=1_main_barcode\t{n_covered}\t/ {len(lib)}",
         f"variants_with_>=1_unflagged_main_barcode\t{n_covered_unflagged}\t/ {len(lib)}\n",
         "# Insert length minus library length (main tier, median per barcode) -- should centre on 0",
         main["median_len_offset"].describe().to_csv(sep="\t")]
with open(os.path.join(out_dir, "qc_summary.tsv"), "w") as fh:
    fh.write("\n".join(lines))

# ---- plots
fig, ax = plt.subplots(2, 2, figsize=(11, 8))
lb = lenbins.assign(bin=lenbins["metric"].str[7:].astype(int)).groupby("bin")["value"].sum()
ax[0, 0].bar(lb.index, lb.values, width=50, align="edge", color="#4C72B0")  # a bin is named by its lower edge
# the x axis ends at 8000 nt, or at the next full 1000 nt above the bin in which 99.5 % of the reads are
# reached when that is further right
top = lb.index[(lb.cumsum() >= 0.995 * lb.sum()).to_numpy().argmax()] if len(lb) else 0
ax[0, 0].set(title="Read length (all basecalled reads)", xlabel="length (nt)", ylabel="reads",
             xlim=(0, max(8000, (top // 1000 + 1) * 1000)))
ax[0, 1].hist(res["n_reads"].clip(upper=100), bins=100, color="#4C72B0")
ax[0, 1].set(title="Reads per corrected barcode (clipped at 100)", xlabel="reads", ylabel="barcodes", yscale="log")
ax[1, 0].hist(main["purity"].dropna(), bins=40, range=(0, 1), color="#4C72B0")
ax[1, 0].set(title="Purity (main tier)", xlabel="fraction of reads supporting call", ylabel="barcodes", yscale="log")
ax[1, 1].hist(per_variant["n_barcodes_main"].clip(upper=100), bins=100, color="#4C72B0")
ax[1, 1].set(title="Barcodes per variant (main tier, clipped at 100)", xlabel="barcodes", ylabel="variants")
fig.tight_layout()
fig.savefig(os.path.join(out_dir, "qc_plots.png"), dpi=130)
print(open(os.path.join(out_dir, "qc_summary.tsv")).read())
