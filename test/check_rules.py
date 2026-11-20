"""Check the merge rules, the tiers and the flags on barcodes and reads written by hand.

usage: check_rules.py work_dir

The two passes of the test cannot show these rules at work. Their barcodes are random, so no two of
them are one bit apart, and every merge joins a read with a wrong bit to its own barcode. Every
simulated read carries a variant of the library between intact flanks, so no barcode ends without a
call, and three of the flags are set on a few barcodes or on none.

Part 1 gives scripts/correct_barcodes.py six pairs of barcodes that are one bit apart and compares
what it merges with the rules (merge_ratio 2, variant_merge_tolerance 3):

  reads and variant of the two barcodes              expected
  10 of variant 0, 2 of variant 0                    merged
  10 of variant 0, 2 of variant 2 (unrelated)        kept apart; merged with require_variant_match false
  10 of variant 0, 2 of variant 1 (2 edits away)     merged; kept apart with variant_merge_tolerance 0
   5 of variant 0, 3 of variant 0                    merged (5 >= 2 * 3 - 1)
   4 of variant 0, 3 of variant 0                    kept apart (4 < 2 * 3 - 1)
   1 of variant 0, 1 of variant 0                    merged, and the cluster is marked merge_tie

Part 2 gives scripts/score_shard.py the reads of part 1 and of five more barcodes (min_reads 3,
purity_flag 0.8, offlib_flag 0.15) and compares tier and flags:

  reads of the barcode                               expected tier and flags
  3 without an insert                                no_variant, no_insert_found
  3 whose insert has no library hit                  no_variant, no_library_hit
  2 of variant 0 and 1 without an insert             low_depth, no flag
  3 that fit variants 0 and 1 equally well           main, low_purity and tie
  3 that are 12 edits away from variant 0 (60 nt)    main, possible_off_library
  the pair with 1 and 1 reads of part 1              low_depth, merge_tie

Part 3 gives the scored table of part 2 to scripts/report.py and reads barcode_variant_map.tsv, which
then holds rows without a call next to rows with one. The six barcodes of part 2 must keep their tier
and flags. The two rows without a call must be empty from variant_idx to median_len_offset. The
columns variant_idx, runner_up_idx, alt_idx and variant_len must hold whole numbers without a decimal
point (60, not 60.0).

The library, the reads table and the output of the three scripts are written to work_dir. The last
line is `RULES PASSED` or `RULES FAILED: <reason>`, and the exit status is 1 after a failure.
"""
import os
import random
import subprocess
import sys

import pandas as pd

if len(sys.argv) != 2:
    sys.exit(f"check_rules.py takes 1 argument, {len(sys.argv) - 1} given\n\n{__doc__}")
work = sys.argv[1]
os.makedirs(work, exist_ok=True)
scripts = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts")
lib_csv, reads_tsv = os.path.join(work, "library.csv"), os.path.join(work, "reads.tsv.gz")

rng = random.Random(1)
first = "".join(rng.choice("ACGT") for _ in range(60))
swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
between = swap[first[0]] + first[1:]  # 1 substitution away from variant 0 and from variant 1
far = "".join(swap[c] if i % 5 == 0 else c for i, c in enumerate(first))  # 12 substitutions away from variant 0
library = [first, swap[first[0]] + swap[first[1]] + first[2:],  # variant 1: variant 0 with 2 substitutions
           "".join(rng.choice("ACGT") for _ in range(60))]
pd.DataFrame({"sequence": library}).to_csv(lib_csv, index=False)

rows = []


def add_reads(barcode, n, status="ok", insert="", top_hits=""):
    rows.extend({"read_id": f"read{len(rows) + i}", "run": "run1", "status": status, "barcode": barcode,
                 "insert": insert, "top_hits": top_hits} for i in range(n))


# part 1: (reads of the first barcode, reads of its neighbour, variant of the neighbour); the first carries variant 0
PAIRS = [(10, 2, 0), (10, 2, 2), (10, 2, 1), (5, 3, 0), (4, 3, 0), (1, 1, 0)]
pairs = []
for k, (n_first, n_second, variant) in enumerate(PAIRS):
    a = ("0000" * k + "1111").ljust(30, "0")  # 30 bits; the pairs are 8 bits apart from each other
    b = a[:-1] + "1"
    pairs.append((a, b))
    add_reads(a, n_first, insert=library[0], top_hits="0:0")
    add_reads(b, n_second, insert=library[variant], top_hits=f"{variant}:0")

# part 2: barcodes that are 4 or more bits away from every other barcode, with the expected tier and flags
single = [("0000" * k + "1111").ljust(24, "0") + "111100" for k in range(5)]
add_reads(single[0], 3, status="no_insert")
add_reads(single[1], 3, insert=library[2])
add_reads(single[2], 2, insert=library[0], top_hits="0:0")
add_reads(single[2], 1, status="no_insert")
add_reads(single[3], 3, insert=between, top_hits="0:1,1:1")
add_reads(single[4], 3, insert=far, top_hits="0:12")
EXPECTED = {single[0]: ("no_variant", "no_insert_found"), single[1]: ("no_variant", "no_library_hit"),
            single[2]: ("low_depth", ""), single[3]: ("main", "low_purity,tie"),
            single[4]: ("main", "possible_off_library"), pairs[5][0]: ("low_depth", "merge_tie")}
pd.DataFrame(rows).to_csv(reads_tsv, sep="\t", index=False)


def run(script, *args):
    """Run one pipeline script. Its messages are shown, the tables it prints are not."""
    cmd = [sys.executable, os.path.join(scripts, script)] + [str(a) for a in args]
    if subprocess.run(cmd, stdout=subprocess.DEVNULL).returncode:
        print(f"RULES FAILED: {script} stopped with an error")
        sys.exit(1)


def correct(variant_tol, require_variant):
    """Run the correction. Returns, for every pair, whether it was merged and whether it is marked merge_tie."""
    out = os.path.join(work, f"groups_{variant_tol}_{require_variant}")
    run("correct_barcodes.py", lib_csv, out, 1, 2, variant_tol, require_variant, reads_tsv)
    clusters = pd.read_csv(os.path.join(out, "barcode_clusters.tsv.gz"), sep="\t", dtype=str)
    root = dict(zip(clusters["barcode"], clusters["corrected_barcode"]))
    shard = pd.read_csv(os.path.join(out, "shard_0.tsv.gz"), sep="\t", dtype=str)
    tie = dict(zip(shard["corrected"], shard["merge_tie"]))
    return ([a in root and root.get(b) == root[a] for a, b in pairs],
            [tie.get(root.get(a)) == "1" for a, _ in pairs])


def tier_and_flags(table, name):
    """Compare the tier and the flags of the barcodes of part 2 in the table `name`."""
    for barcode, want in EXPECTED.items():
        got = (table.at[barcode, "tier"], table.at[barcode, "flags"]) if barcode in table.index else "not reported"
        if got != want:
            reasons.append(f"{name}, barcode {barcode}: expected tier and flags {want}, got {got}")


reasons = []
for name, args, expected in (
        ("the settings of the test", (3, 1), [True, False, True, True, False, True]),
        ("require_variant_match false", (3, 0), [True, True, True, True, False, True]),
        ("variant_merge_tolerance 0", (0, 1), [True, False, False, True, False, True])):
    merged, tie = correct(*args)
    for (n_first, n_second, variant), got, want in zip(PAIRS, merged, expected):
        if got != want:
            reasons.append(f"with {name}, the barcodes with {n_first} and {n_second} reads (variants 0 and "
                           f"{variant}) are {'merged' if got else 'kept apart'}")
    if tie != [False, False, False, False, False, True]:
        reasons.append(f"with {name}, merge_tie does not mark the pair with 1 and 1 reads and no other")

# part 2 scores the shard that the correction wrote with the settings of the test
groups, scored_tsv = os.path.join(work, "groups_3_1"), os.path.join(work, "scored.tsv")
run("score_shard.py", os.path.join(groups, "shard_0.tsv.gz"), lib_csv, scored_tsv, 3, 0.8, 0.15, 0.25, 20)
tier_and_flags(pd.read_csv(scored_tsv, sep="\t", dtype=str, keep_default_na=False).set_index("barcode"),
               "scored table")

# part 3 writes the final tables; report.py needs the read counts of one chunk for its read funnel
n_no_insert = sum(r["status"] == "no_insert" for r in rows)
for kind, counts in (("filter", {"reads_basecalled": len(rows), "length_pass": len(rows), "lenbin_4700": len(rows)}),
                     ("parse", {"status_ok": len(rows) - n_no_insert, "status_no_insert": n_no_insert})):
    pd.DataFrame({"run": "run1", "chunk": 0, "metric": list(counts), "value": list(counts.values())}).to_csv(
        os.path.join(work, f"{kind}_stats.tsv"), sep="\t", index=False)
run("report.py", lib_csv, os.path.join(groups, "correction_stats.tsv"), os.path.join(work, "final"), 1, 1, 1,
    os.path.join(work, "filter_stats.tsv"), os.path.join(work, "parse_stats.tsv"), scored_tsv)
final = pd.read_csv(os.path.join(work, "final", "barcode_variant_map.tsv"), sep="\t", dtype=str,
                    keep_default_na=False).set_index("barcode")
tier_and_flags(final, "final map")
call_cols = final.columns[final.columns.get_loc("variant_idx"):final.columns.get_loc("median_len_offset") + 1]
for barcode in single[:2]:
    filled = [c for c in call_cols if barcode in final.index and final.at[barcode, c] != ""]
    if filled:
        reasons.append(f"final map, barcode {barcode} has no call but a value in {', '.join(filled)}")
for col in ("variant_idx", "runner_up_idx", "alt_idx", "variant_len"):
    odd = [x for x in final[col] if x and not x.isdecimal()]
    if odd:
        reasons.append(f"final map, {col} holds {odd[0]!r} where a whole number without a decimal point belongs")
if reasons:
    print("RULES FAILED: " + "; ".join(reasons))
    sys.exit(1)
print("RULES PASSED")
