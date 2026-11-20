"""Barcode error correction (directional, by read count and variant call) and sharding.

usage: correct_barcodes.py library.csv out_dir n_shards ratio variant_tol require_variant reads1.tsv.gz [...]

require_variant is 0 or 1.

Directional merge (as in UMI-tools 'directional'): barcodes are visited from most to least
abundant; a barcode B one bit away from a cluster member A is absorbed when
    count(A) >= ratio * count(B) - 1
and, if require_variant is 1, when the quick variant calls of B and of the cluster root agree
(the same variant, or two variants within variant_tol edits of each other). The quick variant
call of a barcode is the most frequent best library hit among its reads. If B or the root has
no quick variant call, the merge is allowed.

Outputs in out_dir:
  barcode_clusters.tsv.gz   one row per observed barcode -> corrected barcode
  shard_<i>.tsv.gz          reads grouped by corrected barcode (for pooled scoring)
  correction_stats.tsv
"""
import os
import sys

import pandas as pd

from common import edit_distance, read_library

lib_csv, out_dir = sys.argv[1], sys.argv[2]
n_shards, ratio = int(sys.argv[3]), float(sys.argv[4])
if sys.argv[6] not in ("0", "1"):
    sys.exit(f"require_variant must be 0 or 1, not {sys.argv[6]!r}")
variant_tol, require_variant = int(sys.argv[5]), sys.argv[6] == "1"
inputs = sys.argv[7:]
os.makedirs(out_dir, exist_ok=True)

_, lib_seqs, _ = read_library(lib_csv)

use = ["read_id", "run", "status", "barcode", "insert", "top_hits"]
frames = []
for p in inputs:
    df = pd.read_csv(p, sep="\t", usecols=use, dtype=str, keep_default_na=False)
    frames.append(df[df["status"].isin(["ok", "no_insert"])])
reads = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=use)
n_bits = reads["barcode"].str.len().max() if len(reads) else 0

# ---- counts and quick variant call (most frequent best hit among the reads of a barcode)
counts = reads.groupby("barcode").size().to_dict()
top1 = reads["top_hits"].str.split(":", n=1).str[0]
reads["top1"] = pd.to_numeric(top1.where(reads["top_hits"] != ""), errors="coerce")
quick = (reads.dropna(subset=["top1"]).groupby("barcode")["top1"]
         .agg(lambda s: int(s.value_counts().idxmax())).to_dict())

as_int = {b: int(b, 2) for b in counts}
by_int = {v: k for k, v in as_int.items()}


def variant_ok(child, root):
    if not require_variant:
        return True
    q, r = quick.get(child), quick.get(root)
    if q is None or r is None or q == r:
        return True
    return edit_distance(lib_seqs[q], lib_seqs[r], cap=variant_tol) <= variant_tol


order = sorted(counts, key=lambda b: (-counts[b], b))
root_of = {}
blocked = 0
tie_roots = set()  # clusters where a merge was decided between equal counts (direction ambiguous)
for b in order:
    if b in root_of:
        continue
    root_of[b] = b
    queue = [b]
    while queue:
        cur = queue.pop()
        ci = as_int[cur]
        for i in range(n_bits):
            nb = by_int.get(ci ^ (1 << i))
            if nb is None or nb in root_of:
                continue
            if counts[cur] >= ratio * counts[nb] - 1:
                if variant_ok(nb, b):
                    root_of[nb] = b
                    queue.append(nb)
                    if counts[nb] == counts[cur]:
                        tie_roots.add(b)
                else:
                    blocked += 1

reads["corrected"] = reads["barcode"].map(root_of)

clusters = pd.DataFrame({
    "barcode": list(counts),
    "n_reads": [counts[b] for b in counts],
    "corrected_barcode": [root_of[b] for b in counts],
    "quick_variant_idx": [quick.get(b, "") for b in counts],
})
clusters.to_csv(os.path.join(out_dir, "barcode_clusters.tsv.gz"), sep="\t", index=False)

# ---- shards (by corrected barcode). Every shard file is written, even if empty.
shard_of = {b: as_int[b] % n_shards for b in set(root_of.values())}
reads["shard"] = reads["corrected"].map(shard_of)
reads["merge_tie"] = reads["corrected"].isin(tie_roots).astype(int)
cols = ["corrected", "barcode", "read_id", "run", "status", "insert", "top_hits", "merge_tie"]
for i in range(n_shards):
    part = reads[reads["shard"] == i].sort_values("corrected")
    part[cols].to_csv(os.path.join(out_dir, f"shard_{i}.tsv.gz"), sep="\t", index=False)

n_roots = len(set(root_of.values()))
with open(os.path.join(out_dir, "correction_stats.tsv"), "w") as fh:
    fh.write("metric\tvalue\n")
    fh.write(f"reads_with_full_barcode\t{len(reads)}\n")
    fh.write(f"distinct_raw_barcodes\t{len(counts)}\n")
    fh.write(f"corrected_barcodes\t{n_roots}\n")
    fh.write(f"raw_barcodes_merged\t{len(counts) - n_roots}\n")
    fh.write(f"reads_moved_by_merging\t{int((reads['barcode'] != reads['corrected']).sum())}\n")
    fh.write(f"merges_blocked_by_variant\t{blocked}\n")
    fh.write(f"clusters_with_equal_count_merge\t{len(tie_roots)}\n")
print(f"{len(counts)} raw barcodes -> {n_roots} corrected; {blocked} merges blocked by variant mismatch")
