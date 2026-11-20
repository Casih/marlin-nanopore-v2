"""Pooled scoring: assign one library variant to each corrected barcode.

usage: score_shard.py shard.tsv.gz library.csv out.tsv min_reads purity_flag offlib_flag collision_frac max_union

For every barcode group:
  * candidates = union of the top hits of its reads (most frequently listed first, at most max_union)
  * each read's insert is aligned (global edit distance) to every candidate; distances are capped
    at 30% of the insert length (at least 10 edits) and divided by the insert length, so a read
    with an insert of 34 nt or more adds about 0.3 at most whatever the variant length, and a
    junk read cannot dominate. A shorter insert can add more (11/15 at 15 nt), so one such read
    can outweigh two long ones
  * score(candidate) = sum over reads of that normalised distance; lowest score wins
  * margin  = score of the runner up minus score of the winner (roughly: how many reads' worth
    of evidence separates the two; e.g. 0.3 = the maximum penalty of one read of 34 nt or more)
  * purity  = fraction of reads whose own best candidate is the winner (ties count 0.5)
  * alt     = most common best candidate among the reads that disagree (possible collision)
"""
import collections
import statistics
import sys

import pandas as pd

from common import edit_distance, read_library

shard, lib_csv, out_path = sys.argv[1:4]
min_reads = int(sys.argv[4])
purity_flag, offlib_flag, collision_frac = float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
max_union = int(sys.argv[8])
if max_union < 1:
    sys.exit(f"max_union must be 1 or more, not {max_union} (setting max_union_candidates)")

_, lib_seqs, lib_ids = read_library(lib_csv)

df = pd.read_csv(shard, sep="\t", dtype=str, keep_default_na=False)

cols = ["barcode", "n_reads", "n_reads_scored", "n_raw_barcodes", "reads_per_run",
        "variant_idx", "variant_id", "variant_len", "score",
        "runner_up_idx", "runner_up_id", "margin", "purity", "alt_idx", "alt_id", "alt_frac",
        "median_norm_dist", "median_len_offset", "tier", "flags"]
rows = []

for bc, g in df.groupby("corrected", sort=False):
    row = dict.fromkeys(cols, "")
    row["barcode"] = bc
    row["n_reads"] = len(g)
    row["n_raw_barcodes"] = g["barcode"].nunique()
    row["reads_per_run"] = ";".join(f"{r}:{n}" for r, n in sorted(g["run"].value_counts().items()))
    s = g[g["insert"] != ""]
    row["n_reads_scored"] = len(s)
    if len(s) == 0:
        row["tier"] = "no_variant"
        row["flags"] = "no_insert_found"
        rows.append(row)
        continue

    # union of candidates; distances found by the search of each read are reused
    listed = collections.Counter()
    known = []
    for hits in s["top_hits"]:
        d = {}
        for h in filter(None, hits.split(",")):
            c, dist = h.split(":")
            d[int(c)] = int(dist)
            listed[int(c)] += 1
        known.append(d)
    cands = [c for c, _ in listed.most_common(max_union)]
    if not cands:
        row["tier"] = "no_variant"
        row["flags"] = "no_library_hit"
        rows.append(row)
        continue

    inserts = list(s["insert"])
    caps = [max(10, int(0.3 * len(x))) for x in inserts]
    D = []  # D[read][cand_pos]
    for ins, cap, kn in zip(inserts, caps, known):
        D.append([min(kn[c], cap + 1) if c in kn else edit_distance(ins, lib_seqs[c], cap) for c in cands])
    inv = [1.0 / max(len(x), 1) for x in inserts]
    totals = [sum(D[r][j] * inv[r] for r in range(len(D))) for j in range(len(cands))]
    order = sorted(range(len(cands)), key=lambda j: (totals[j], j))
    w = order[0]
    win = cands[w]

    support, alt = 0.0, collections.Counter()
    for dr in D:
        others = [dr[j] for j in range(len(cands)) if j != w]
        mo = min(others) if others else float("inf")
        if dr[w] < mo:
            support += 1
        elif dr[w] == mo:
            support += 0.5
        else:
            alt[cands[min((j for j in range(len(cands)) if j != w), key=lambda j: dr[j])]] += 1
    n = len(D)
    purity = support / n

    row.update(variant_idx=win, variant_id=lib_ids[win], variant_len=len(lib_seqs[win]),
               score=round(totals[w], 4), purity=f"{purity:.3f}")
    if len(order) > 1:
        ru = cands[order[1]]
        row.update(runner_up_idx=ru, runner_up_id=lib_ids[ru], margin=round(totals[order[1]] - totals[w], 4))
    if alt:
        a, na = alt.most_common(1)[0]
        row.update(alt_idx=a, alt_id=lib_ids[a], alt_frac=f"{na / n:.3f}")
    else:
        na = 0
    norm = [D[r][w] / max(len(lib_seqs[win]), 1) for r in range(n)]
    row["median_norm_dist"] = f"{statistics.median(norm):.4f}"
    row["median_len_offset"] = statistics.median(len(x) - len(lib_seqs[win]) for x in inserts)

    flags = []
    row["tier"] = "main" if n >= min_reads else "low_depth"
    if n >= 3 and purity < purity_flag:
        flags.append("low_purity")
    if n >= 3 and na >= 2 and na / n >= collision_frac:
        flags.append("possible_collision")
    if row["margin"] != "" and row["margin"] < 1e-9:
        flags.append("tie")
    if g["merge_tie"].iloc[0] == "1":
        flags.append("merge_tie")
    if statistics.median(norm) > offlib_flag:
        flags.append("possible_off_library")
    row["flags"] = ",".join(flags)
    rows.append(row)

pd.DataFrame(rows, columns=cols).to_csv(out_path, sep="\t", index=False)
