"""Check how well the inserts match the library, in both orientations.

usage: python scripts/diagnose_inserts.py <out_dir>/reads/<run>/chunk_N.tsv.gz library.csv [n_reads]

Takes a random sample of reads with status 'ok' (n_reads, default 1000) and reports:
  * the distance of each insert to its closest library variant, for the insert as written in
    the reads table and for its reverse complement
  * whether the library variant lies INSIDE the insert with extra bases around it, or the
    insert lies INSIDE the library variant
  * up to five example inserts, each aligned to its closest library variant

An insert has no library hit when the library search finds no candidate for it (no shared
11-mer). It then counts with a distance / length of 1.

The reads table holds the insert after insert_revcomp and insert_prefix of the config were
applied. What the report says about these two settings:
  * The reverse complement matches better than the insert as written: change insert_revcomp
    to the other value.
  * The insert is shorter than the library variant by a constant number of bases (insert
    length minus library length), and the insert starts that many bases inside the library
    variant: the first bases of every library sequence lie inside a flank. Give them as
    insert_prefix.
Then run the pipeline again.
"""
import statistics
import sys

import edlib
import pandas as pd

from common import Library, revcomp

if len(sys.argv) not in (3, 4):
    sys.exit(f"diagnose_inserts.py takes 2 or 3 arguments, {len(sys.argv) - 1} given\n\n{__doc__}")
reads_path, lib_csv = sys.argv[1], sys.argv[2]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 1000

df = pd.read_csv(reads_path, sep="\t", dtype=str, keep_default_na=False)
if "status" not in df.columns or "insert" not in df.columns:
    sys.exit(f"{reads_path} is not a reads table: it needs the columns 'status' and 'insert'")
df = df[df["status"] == "ok"]
if df.empty:
    sys.exit(f"no read with the status 'ok' in {reads_path}: there is no insert to compare. "
             "The reads per status are counted in stats/parse_<run>_N.tsv below out_dir.")
rows = df.sample(min(n, len(df)), random_state=1)
lib = Library(lib_csv)


def best(seq):
    hits = lib.best_matches(seq, top_k=1, max_candidates=300)
    if not hits:
        return None, None
    c, d = hits[0]
    return c, d / max(len(seq), 1)


fw, rc, rc_better, examples = [], [], 0, []
hit_fw = hit_rc = 0
lib_in_ins, ins_in_lib, ins_starts = [], [], []
for ins in rows["insert"]:
    cf, df_ = best(ins)
    cr, dr = best(revcomp(ins))
    fw.append(1.0 if df_ is None else df_)
    rc.append(1.0 if dr is None else dr)
    hit_fw += df_ is not None
    hit_rc += dr is not None
    use_rc = dr is not None and (df_ is None or dr < df_)
    if use_rc:
        rc_better += 1
    c, q = (cr, revcomp(ins)) if use_rc else (cf, ins)
    if c is not None:
        L = lib.seqs[c]
        a = edlib.align(L, q, mode="HW", task="locations")      # library variant inside insert
        b = edlib.align(q, L, mode="HW", task="locations")      # insert inside library variant
        lib_in_ins.append((a["editDistance"] / len(L), len(q) - len(L), a["locations"][0] if a["locations"] else None))
        ins_in_lib.append(b["editDistance"] / max(len(q), 1))
        if b["locations"]:
            ins_starts.append(b["locations"][0][0])
        if len(examples) < 5:
            examples.append((q, L, lib.names[c]))

print(f"reads checked: {len(fw)}")
print(f"median distance / length, insert as written            : {statistics.median(fw):.3f}")
print(f"median distance / length, reverse complement           : {statistics.median(rc):.3f}")
print(f"reverse complement matches better in                   : {rc_better / len(fw):.1%} of reads")
print(f"good matches (<= 0.10), as written / reverse complement: {sum(x <= 0.10 for x in fw) / len(fw):.1%} / {sum(x <= 0.10 for x in rc) / len(rc):.1%}")
print(f"reads with a library hit, as written / reverse complement / either: "
      f"{hit_fw} / {hit_rc} / {len(lib_in_ins)}")
if lib_in_ins:
    print("the lines below and the examples use the reads with a hit, each in the orientation that matches better")
    print(f"median distance with library variant allowed to sit INSIDE insert: {statistics.median(x[0] for x in lib_in_ins):.3f}")
    print(f"median distance with insert allowed to sit INSIDE library variant: {statistics.median(ins_in_lib):.3f}")
    offs = [x[1] for x in lib_in_ins]
    print(f"insert length minus library length: median {statistics.median(offs)}, quartiles "
          f"{statistics.quantiles(offs, n=4) if len(offs) > 1 else 'n/a'}")
    starts = [x[2][0] for x in lib_in_ins if x[2]]
    print(f"where the library variant starts inside the insert (median nt): {statistics.median(starts) if starts else 'n/a'}")
    print(f"where the insert starts inside the library variant (median nt): {statistics.median(ins_starts) if ins_starts else 'n/a'}")
print("\nexamples (closest library variant on the line 'lib', insert on the line 'read'):")
for q, L, name in examples:
    r = edlib.align(L, q, mode="NW", task="path")
    nice = edlib.getNiceAlignment(r, L, q)
    print(f"\nvariant_id {name}  (insert {len(q)} nt, library {len(L)} nt, edit distance {r['editDistance']})")
    print("  lib   " + nice["query_aligned"])
    print("        " + nice["matched_aligned"])
    print("  read  " + nice["target_aligned"])
