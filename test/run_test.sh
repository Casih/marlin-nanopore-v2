#!/usr/bin/env bash
# Test of the whole pipeline on simulated reads. It needs neither a GPU nor dorado. Run it from the
# repository folder:
#   bash test/run_test.sh
# First the script checks fix_gfa.py: a copy of the graph with CRLF line endings, blanks between the
# fields and sequences in lower case must give the same normalised graph, and a graph without
# UPSTREAM must be refused. The files of this check are in test_sim/graph_check/.
# Then test/check_make_gfa.py checks scripts/make_gfa.py, which writes a graph from a FASTA file of
# the plasmid: examples/example_plasmid.fasta must give ref.gfa of the repository, a plasmid with the
# variant on the side of bit 0 must give a graph on the other strand, and FASTA files with a
# misplaced N or a missing bit must be refused.
# Then test/check_rules.py checks the merge rules, the tiers and the flags on barcodes and reads
# written by hand.
# Pass 1 uses the example library and the ref.gfa of the repository, with the library written on
# the strand of the graph. Pass 2 makes a small library that is written on the opposite strand and
# whose first bases lie inside the SPACER3 flank. Pass 3 puts the segments of ref.gfa together with
# the variant on the side of bit 0, lets scripts/make_gfa.py write the graph of that plasmid, which
# runs from bit 29 down to bit 0, and uses the example library. Each pass simulates reads, runs the
# pipeline and compares the final tables with the truth. The script stops at the first step that
# fails.
# Pass 1 also builds the viewer and checks that examples/example_viewer.html, a copy of that page,
# was built from the current viewer/viewer_template.html.
# Pass 1 writes to test_sim/ (pipeline output in test_sim/out, viewer at test_sim/viewer.html),
# pass 2 to test_sim/opposite/, pass 3 to test_sim/turned/, test/check_rules.py to test_sim/rules/
# and test/check_make_gfa.py to test_sim/make_gfa/.
# Environment variables: SIM (folder to write to), LIB (library of pass 1), GFA (graph of passes 1
# and 2; it needs 30 bits), CORES (default 4). Pass 3 always uses the example library and ref.gfa of
# the repository.
set -euo pipefail
SIM=${SIM:-test_sim}
LIB=${LIB:-examples/example_library_design.csv}
GFA=${GFA:-ref.gfa}
# a trailing slash or a leading ./ would make Snakemake warn about every path of every job
SIM=${SIM%/}; SIM=${SIM#./}; LIB=${LIB#./}; GFA=${GFA#./}
if [ ! -f Snakefile ] || [ ! -f test/simulate_reads.py ]; then
    echo "run this script from the repository folder: bash test/run_test.sh" >&2
    exit 1
fi
for f in "$GFA" "$LIB"; do
    [ -f "$f" ] || { echo "file not found: $f" >&2; exit 1; }
done

# run_pipeline <folder> <library> <insert_revcomp> <insert_prefix> [graph]
# Joins test/config.test.yaml and the settings of one pass into <folder>/config.yaml, runs the
# pipeline on the reads in <folder>/fastq, compares the final tables with <folder>/truth.tsv, with
# min_reads and with the library, and runs scripts/neighbour_pairs.py on the map.
run_pipeline() {
    {
        cat test/config.test.yaml
        cat <<EOF
out_dir: "$1/out"
gfa: "${5:-$GFA}"
library: "$2"
runs:
  run1: {fastq_dir: "$1/fastq/run1"}
  run2: {fastq_dir: "$1/fastq/run2"}
  run3: {fastq_dir: "$1/fastq/run3"}
insert_revcomp: $3
insert_prefix: "$4"
EOF
    } > "$1/config.yaml"
    # --forceall: every step runs, also when outputs of an earlier test are still in the folder
    snakemake --forceall --cores "${CORES:-4}" --configfile "$1/config.yaml" -q
    awk -F'\t' '$1 == "reads_basecalled" {n = $NF}
        $1 == "length_pass" && 10 * $NF < 9 * n {
            print "WARNING: only " $NF " of the " n " simulated reads pass the length filter."
            print "The molecules do not fit the read length window of test/config.test.yaml."
        }' "$1/out/final/qc_summary.tsv"
    python test/evaluate.py "$1/truth.tsv" "$1/out/final/barcode_variant_map.tsv" "$1/config.yaml"
    # scripts/neighbour_pairs.py must run on the map without an error
    python scripts/neighbour_pairs.py "$1/out/final/barcode_variant_map.tsv" > /dev/null
}

echo "=== Graph check ==="
CHK=$SIM/graph_check
mkdir -p "$CHK"
python scripts/fix_gfa.py "$GFA" "$CHK/clean.gfa"
# the same graph with CRLF line endings, blanks between the fields and sequences in lower case
awk 'BEGIN { OFS = "  "; ORS = "\r\n" } $1 == "S" { $3 = tolower($3) } { $1 = $1; print }' "$GFA" \
    > "$CHK/other_layout.gfa"
python scripts/fix_gfa.py "$CHK/other_layout.gfa" "$CHK/other_layout.clean.gfa"
cmp "$CHK/clean.gfa" "$CHK/other_layout.clean.gfa"
# the same graph with another name for UPSTREAM: fix_gfa.py must stop and name the missing segment
sed 's/UPSTREAM/BACKBONE/' "$GFA" > "$CHK/no_upstream.gfa"
if python scripts/fix_gfa.py "$CHK/no_upstream.gfa" "$CHK/no_upstream.clean.gfa" 2> "$CHK/no_upstream.err" \
        || ! grep -q "missing segment UPSTREAM" "$CHK/no_upstream.err"; then
    echo "Graph check failed: fix_gfa.py must stop with 'missing segment UPSTREAM' for $CHK/no_upstream.gfa"
    exit 1
fi
echo "Graph check passed."

echo
echo "=== Graph made from a FASTA file of the plasmid ==="
# this check always uses ref.gfa and examples/example_plasmid.fasta of the repository, not $GFA
python test/check_make_gfa.py "$SIM/make_gfa"

echo
echo "=== Merge rules, tiers and flags on barcodes written by hand ==="
python test/check_rules.py "$SIM/rules"

echo
echo "=== Pass 1 of 3: library written on the strand of the graph ==="
# 1500 barcodes, 8 reads each on average, seed 11, 5 % of the reads with one wrong bit,
# 8 % of the variants without any barcode
# test/hard_variants.txt, if it exists, lists the hard variants of the library of pass 1
HARD=-
if [ -f test/hard_variants.txt ]; then HARD=test/hard_variants.txt; fi
python test/simulate_reads.py "$GFA" "$LIB" "$SIM" 1500 8 11 0.05 0.08 0 - "$HARD"
run_pipeline "$SIM" "$LIB" false ""
python viewer/build_viewer.py --final "$SIM/out/final" --library "$LIB" \
    --title "Example run (simulated)" -o "$SIM/viewer.html"
# examples/example_viewer.html is a copy of this page. It must hold the text of the current viewer
# template. The data are not compared, because calls can differ with the version of the aligner.
python -c '
import os, sys
template, example, fresh = sys.argv[1:4]
fix = f"Copy the page of this test over it: cp {fresh} {example}"
if not os.path.isfile(example):
    sys.exit(f"{example} is missing. {fix}")
page, at = open(example, encoding="utf-8").read(), 0
for part in open(template, encoding="utf-8").read().replace("__TITLE__", "__PAYLOAD__").split("__PAYLOAD__"):
    at = page.find(part, at)
    if at < 0:
        sys.exit(f"{example} was not built from the current {template}. {fix}")
    at += len(part)
' viewer/viewer_template.html examples/example_viewer.html "$SIM/viewer.html"

echo
echo "=== Pass 2 of 3: library written on the opposite strand, first bases inside the SPACER3 flank ==="
# insert_prefix of this pass: the reverse complement of the first 3 bases of SPACER3
PREFIX=$(python -c '
import sys
sys.path.insert(0, "scripts")
from common import load_gfa_segments, revcomp
print(revcomp(load_gfa_segments(sys.argv[1])["SPACER3"][:3]))
' "$GFA")
echo "insert_prefix taken from $GFA: $PREFIX"
OPP=$SIM/opposite
mkdir -p "$OPP"
# 150 variants that all start with the prefix, seed 2, 20 of them near duplicates
python test/make_example_library.py "$OPP/library.csv" 150 2 20 "$PREFIX"
# 300 barcodes, 8 reads each on average, seed 12, wrong bits and missing variants as in pass 1
python test/simulate_reads.py "$GFA" "$OPP/library.csv" "$OPP" 300 8 12 0.05 0.08 1 "$PREFIX"
run_pipeline "$OPP" "$OPP/library.csv" true "$PREFIX"

echo
echo "=== Pass 3 of 3: variant on the side of bit 0, graph written by scripts/make_gfa.py ==="
TURN=$SIM/turned
mkdir -p "$TURN"
# The plasmid: the segments of ref.gfa put together the other way round. First the single N of the
# variant, then the bases up to bit 0 with a run of 12 N in them, the 30 bits with the barcode
# 0101...01, and the bases after the last bit with their run of 20 N.
python -c '
import sys
sys.path.insert(0, "scripts")
from common import load_gfa_segments, revcomp
s = load_gfa_segments(sys.argv[1])
to_bit0 = revcomp(s["SPACER2"])
to_bit0 = to_bit0[:600] + "N" * 12 + to_bit0[612:]
bits = "".join(s[f"BIT{i}{state}"] + (s["SPACER1"] if i == 14 else "") for i, state in enumerate(["OFF", "ON"] * 15))
print(">turned_plasmid\n" + revcomp(s["SPACER3"]) + "N" + to_bit0 + bits + revcomp(s["UPSTREAM"]))
' ref.gfa > "$TURN/plasmid.fasta"
python scripts/make_gfa.py "$TURN/plasmid.fasta" "$TURN/ref.gfa" > "$TURN/make_gfa.txt"
if ! grep -q "the graph runs from BIT29 to BIT0" "$TURN/make_gfa.txt"; then
    echo "Pass 3 failed: scripts/make_gfa.py must write a graph that runs from BIT29 to BIT0, see $TURN/make_gfa.txt"
    exit 1
fi
# 300 barcodes, 8 reads each on average, seed 13, wrong bits and missing variants as in pass 1
python test/simulate_reads.py "$TURN/ref.gfa" examples/example_library_design.csv "$TURN" 300 8 13 0.05 0.08 0 -
run_pipeline "$TURN" examples/example_library_design.csv false "" "$TURN/ref.gfa"

echo
echo "All three passes passed. Pass 1: $SIM/out/final and $SIM/viewer.html. Pass 2: $OPP/out/final. Pass 3: $TURN/out/final."
