#!/usr/bin/env python3
"""Build a standalone HTML viewer for one pipeline run: QC overview plus a variant browser.

usage: build_viewer.py --final OUT_DIR/final --library library.csv -o viewer.html
                       [--title "my run"] [--qc-dir notebook/QC_outputs] [--fragment]

Reads the four files the pipeline writes to out_dir/final/ and the library CSV, and writes ONE
html file with all data inside it. Open it in a current Chrome, Firefox, Edge or Safari: no
server, no internet needed.

  --final     folder with barcode_variant_map.tsv, variant_summary.tsv, qc_summary.tsv and
              (optionally) qc_plots.png
  --library   the library CSV the run used. Rows are matched to the map by row number
              (variant_idx), so it must be the same file. Every column is shown in the variant
              detail and is searchable.
  --qc-dir    optional folder of figures (for example the notebook's QC_outputs/). Every PNG in
              it is added, so the folder should hold the figures of this run only.
  --fragment  write the page without the <html>/<head>/<body> wrapper

The file holds the library and every main and low depth barcode, so it is as private as the
library itself.
"""
import argparse
import base64
import datetime
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd

# the flags a barcode with a call can carry
FLAGS = ["low_purity", "possible_collision", "tie", "merge_tie", "possible_off_library"]
TEXT_COLS = ["barcode", "variant_id", "runner_up_id", "alt_id"]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--final", required=True)
ap.add_argument("--library", required=True)
ap.add_argument("-o", "--out", required=True)
ap.add_argument("--title", default="Nanopore run")
ap.add_argument("--qc-dir")
ap.add_argument("--fragment", action="store_true")
a = ap.parse_args()
if not os.path.isfile(a.library):
    sys.exit(f"missing {a.library}")
if a.qc_dir and not os.path.isdir(a.qc_dir):
    sys.exit(f"missing folder {a.qc_dir}")
if os.path.isdir(a.out) or not os.path.isdir(os.path.dirname(os.path.abspath(a.out))):
    sys.exit(f"cannot write {a.out}: give a file name in a folder that exists")


def need(name):
    p = os.path.join(a.final, name)
    if not os.path.exists(p):
        sys.exit(f"missing {p}")
    return p


# ------------------------------------------------------------------ inputs
# barcodes and IDs stay text; only an empty field is a missing value, so an ID such as NA is kept
m = pd.read_csv(need("barcode_variant_map.tsv"), sep="\t", dtype=dict.fromkeys(TEXT_COLS, str),
                keep_default_na=False, na_values=[""])
# the library: every cell is text, sequences are stripped and upper cased,
# the ID is column 'variant_id' or the row number when that column is absent
lib = pd.read_csv(a.library, dtype=str, keep_default_na=False)
lib = lib[[c for c in lib.columns if not c.startswith("Unnamed: ")]]
if "sequence" not in lib.columns:
    sys.exit(f"library CSV needs a 'sequence' column; {a.library} has the columns {list(lib.columns)}")
n_lib = len(lib)
seqs = [s.strip().upper() for s in lib["sequence"]]
ids = lib["variant_id"].tolist() if "variant_id" in lib.columns else [str(i) for i in range(n_lib)]
vsum = pd.read_csv(need("variant_summary.tsv"), sep="\t", dtype=str, keep_default_na=False)
if len(vsum) != n_lib:
    sys.exit(f"library has {n_lib} rows but variant_summary.tsv has {len(vsum)}: "
             "this is not the library the run used")
run_ids = vsum["variant_id"].tolist()
if run_ids != ids:
    i = next(i for i in range(n_lib) if run_ids[i] != ids[i])
    sys.exit(f"library row {i} has the variant ID {ids[i]!r} but variant_summary.tsv has {run_ids[i]!r}: "
             "this is not the library the run used")
if m.empty:
    sys.exit("barcode_variant_map.tsv holds no barcode")
called = m["variant_idx"].dropna()
if len(called) and (called.min() < 0 or called.max() >= n_lib):
    sys.exit("barcode map refers to library rows that do not exist: wrong library CSV")
chk = m.dropna(subset=["variant_idx"])
if "variant_id" in m.columns:
    want = [ids[i] for i in chk["variant_idx"].astype(int)]
    got = chk["variant_id"].fillna("").tolist()
    if want != got:
        sys.exit("variant IDs in the barcode map do not match the library rows: wrong library CSV")
n_len = int((chk["variant_len"].to_numpy() != [len(seqs[i]) for i in chk["variant_idx"].astype(int)]).sum())
if n_len:
    sys.exit(f"variant_len differs from the length of the library sequence for {n_len:,} of {len(chk):,} "
             "barcodes with a call: wrong library CSV")

m["flags"] = m["flags"].fillna("")
n_bits = int(m["barcode"].str.len().max())
if n_bits > 53:
    sys.exit(f"the barcodes have {n_bits} bits: the viewer stores a barcode as one number and takes at most 53 bits")
tier_counts = {k: int(v) for k, v in m["tier"].value_counts().items()}


def has_flag(flags, name):
    """True where the flags of a barcode (separated by commas) include `name`. 'tie' is not 'merge_tie'."""
    return flags.map(lambda s: name in s.split(",")).astype(bool)


# ------------------------------------------------------------------ qc_summary.tsv
def parse_summary(path):
    sections, name = {}, None
    for line in open(path, encoding="utf-8").read().splitlines():
        if line.startswith("#"):
            name = line.lstrip("# ").strip()
            sections[name] = []
        elif line.strip() and name:
            sections[name].append(line.split("\t"))
    return sections


sec = parse_summary(need("qc_summary.tsv"))
funnel = {"runs": [], "rows": []}
for k, rows in sec.items():
    if k.startswith("Read funnel") and rows:
        funnel["runs"] = rows[0][1:]
        funnel["rows"] = [[r[0]] + [int(float(x)) if x else 0 for x in r[1:]] for r in rows[1:]]
correction = [[r[0], int(float(r[1]))] for k, rows in sec.items() if k.startswith("Barcode correction")
              for r in rows[1:] if len(r) > 1]

# ------------------------------------------------------------------ barcodes (main + low depth)
b = m[m["tier"].isin(["main", "low_depth"]) & m["variant_idx"].notna()].copy()
b["variant_idx"] = b["variant_idx"].astype(int)
b = b.sort_values(["variant_idx", "n_reads_scored"], ascending=[True, False])


def num(col, scale=1):
    v = pd.to_numeric(b[col], errors="coerce") if col in b.columns else pd.Series(np.nan, index=b.index)
    return [-1 if pd.isna(x) else int(round(x * scale)) for x in v]


flag_mask = np.zeros(len(b), dtype=int)
for i, f in enumerate(FLAGS):
    flag_mask |= has_flag(b["flags"], f).values.astype(int) << i

barcodes = {
    "bc": [int(s, 2) for s in b["barcode"]],
    "vidx": b["variant_idx"].tolist(),
    "n": num("n_reads"),
    "ns": num("n_reads_scored"),
    "raw": num("n_raw_barcodes"),
    "pur": num("purity", 1000),
    "mar": num("margin", 100),
    "dist": num("median_norm_dist", 1000),
    "tier": (b["tier"] == "low_depth").astype(int).tolist(),
    "fl": flag_mask.tolist(),
    "alt": num("alt_idx"),
    "altf": num("alt_frac", 1000),
}

# ------------------------------------------------------------------ histograms
main = m[m["tier"] == "main"]


def edges_hist(values, edges, labels):
    counts, _ = np.histogram(values, bins=edges)
    return {"labels": labels, "values": [int(x) for x in counts]}


pow_edges = [1, 2, 3, 5, 9, 17, 33, 65, 129, 257, 513, 1025, 1e12]
pow_labels = ["1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", "65-128", "129-256", "257-512", "513-1024", ">1024"]
reads_h = edges_hist(m["n_reads"].dropna(), pow_edges, pow_labels)

pur = pd.to_numeric(main["purity"], errors="coerce").dropna()
# 20 bins of 0.05, counted in thousandths: a purity that lies on a bin edge (0.6, 0.95) goes into
# the bin that starts there, and 1 goes into the last bin
pur_bin = np.clip((pur.to_numpy() * 1000).round().astype(int) // 50, 0, 19)
pur_h = {"labels": [f"{x:.2f}" for x in np.linspace(0, 0.95, 20)],
         "values": [int(x) for x in np.bincount(pur_bin, minlength=20)]}

per_var = b.groupby("variant_idx").size().reindex(range(n_lib), fill_value=0)  # all seen barcodes
bpv_h = edges_hist(per_var, [0, 1, 2, 3, 5, 9, 17, 33, 65, 1e12],
                   ["0", "1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", ">64"])

# a median of x.5 goes into the next higher bar
off = np.floor(pd.to_numeric(main["median_len_offset"], errors="coerce").dropna().clip(-10, 10) + 0.5)
off_h = {"labels": ["≤-10"] + [str(i) for i in range(-9, 10)] + ["≥10"],
         "values": [int((off == i).sum()) for i in range(-10, 11)]}

bits = np.array([[c == "1" for c in s] for s in main["barcode"].dropna()], dtype=float)
bit_h = {"labels": [str(i) for i in range(n_bits)],
         "values": [round(float(x), 4) for x in (bits.mean(axis=0) if len(bits) else np.zeros(n_bits))]}

flag_counts = [["none", int((main["flags"] == "").sum())]] + \
              [[f, int(has_flag(main["flags"], f).sum())] for f in FLAGS]


# ------------------------------------------------------------------ figures
def png(path):
    return "data:image/png;base64," + base64.b64encode(open(path, "rb").read()).decode()


figures = []
p = os.path.join(a.final, "qc_plots.png")
if os.path.exists(p):
    figures.append({"name": "qc_plots.png (pipeline report)", "src": png(p)})
if a.qc_dir:
    for f in sorted(os.listdir(a.qc_dir)):
        if f.lower().endswith(".png"):
            figures.append({"name": f, "src": png(os.path.join(a.qc_dir, f))})

# ------------------------------------------------------------------ payload
extra_cols = [c for c in lib.columns if c not in ("sequence", "variant_id")]
payload = {
    "generated": datetime.date.today().isoformat(),
    "n_bits": n_bits,
    "flags": FLAGS,
    "tiers": tier_counts,
    "n_barcodes_total": int(len(m)),
    "funnel": funnel,
    "correction": correction,
    "flag_counts": flag_counts,
    "median_reads_main": float(main["n_reads"].median()) if len(main) else None,
    "median_offset_main": float(pd.to_numeric(main["median_len_offset"], errors="coerce").median()) if len(main) else None,
    "hist": {"reads": reads_h, "purity": pur_h, "bpv": bpv_h, "offset": off_h, "bits": bit_h},
    "lib": {
        "id": ids,
        "seq": seqs,
        "extra_cols": extra_cols,
        "extra": [lib[c].tolist() for c in extra_cols],
    },
    "bc": barcodes,
    "figures": figures,
}
blob = base64.b64encode(gzip.compress(json.dumps(payload, separators=(",", ":")).encode(), 6)).decode()

here = os.path.dirname(os.path.abspath(__file__))
page = open(os.path.join(here, "viewer_template.html"), encoding="utf-8").read()   # the page is UTF-8
title = a.title.replace("&", "&amp;").replace("<", "&lt;")
# the payload goes in first: base64 holds no underscore, so the title cannot land inside it,
# and a title that holds the text of the payload marker stays as it is
page = page.replace("__PAYLOAD__", blob).replace("__TITLE__", title)
if not a.fragment:
    page = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width, initial-scale=1">\n</head>\n<body>\n'
            + page + "\n</body>\n</html>\n")
with open(a.out, "w", encoding="utf-8") as fh:
    fh.write(page)
n_fig = f"{len(figures)} figure" + ("" if len(figures) == 1 else "s")
print(f"{len(b):,} barcodes with a call, {n_lib:,} library variants, {n_fig} -> {a.out} "
      f"({os.path.getsize(a.out) / 1e6:.1f} MB)")
