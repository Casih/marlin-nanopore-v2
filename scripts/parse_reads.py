"""Parse the reads of one chunk. For every read: the barcode from the GraphAligner path, the insert
from the alignment of the two flanks, and a search of the insert against the variant library.

usage: parse_reads.py reads.fastq.gz aln.gaf ref.clean.gfa library.csv out.tsv.gz stats.tsv run chunk
                      min_identity flank_len max_flank_err insert_min insert_max top_k max_candidates
                      insert_revcomp insert_prefix

All 17 arguments are required. insert_revcomp is 0 or 1. top_k and max_candidates are at least 1.

insert_revcomp=1: the library is written on the strand opposite to ref.gfa, so the cut out insert is
reverse complemented before matching. insert_revcomp=0: the insert is matched as it was cut out.
insert_prefix: bases that open every library sequence but lie inside the SPACER3 flank of the graph;
they are put back in front of the insert after reverse complementing. Give them as written in the
library: SPACER3 starts with their reverse complement. '-' = none. With insert_revcomp=0 the prefix
is put in front of the insert too; the bases then lie inside the SPACER2 flank, which ends with them.
The script stops if the spacer does not hold the prefix at that place or if more than half of the
library sequences do not start with it. When some but at most half do not, it prints one line that
starts with WARNING.

out.tsv.gz has one row per read that passed the length filter, with a `status`:
  ok                 full barcode and insert found
  no_insert          full barcode, but a flank was not found, or the cut out insert is shorter than
                     insert_min or longer than insert_max
  no_alignment       GraphAligner produced nothing for the read
  low_identity       best alignment identity < min_identity
  incomplete_barcode alignment does not cover UPSTREAM..SPACER2 with all bits exactly once
  mixed_orientation  path mixes > and < (should not happen with this graph)
The barcode is read from the path of the alignment: a read gets a state for every bit on its path,
also when it holds no bases of that bit segment, and min_identity is tested on the whole alignment.
A read of a molecule that lacks one bit segment therefore gets the status ok.
The columns insert and insert_len hold the insert as it is matched: reverse complemented if
insert_revcomp=1, with the prefix in front.
orient is + for a read on the strand of the graph and - for a read on the opposite strand. identity
is the number of matching bases divided by the block length of the best GAF line. flank2_ed and
flank3_ed are the edit distances of the SPACER2 flank and of the SPACER3 flank to the read. In a
no_insert row both are empty when the SPACER2 flank was not found, only flank3_ed is empty when the
SPACER3 flank was not found, and both are filled when the length of the cut out insert is outside
insert_min to insert_max.
stats.tsv has the number of reads with each status.
"""
import collections
import gzip
import re
import sys

from common import Library, bit_names, find_flank, load_gfa_segments, read_fastq, revcomp

if len(sys.argv) != 18:
    sys.exit(f"parse_reads.py takes 17 arguments, {len(sys.argv) - 1} given\n\n{__doc__}")
(fq, gaf, gfa, lib_csv, out_path, stats_path, run, chunk) = sys.argv[1:9]
min_identity = float(sys.argv[9])
flank_len = int(sys.argv[10])
max_flank_err = float(sys.argv[11])
insert_min, insert_max = int(sys.argv[12]), int(sys.argv[13])
top_k, max_candidates = int(sys.argv[14]), int(sys.argv[15])
if top_k < 1 or max_candidates < 1:
    sys.exit("top_k (config key per_read_top_k) and max_candidates must be at least 1, "
             f"not {top_k} and {max_candidates}")
if sys.argv[16] not in ("0", "1"):
    sys.exit(f"insert_revcomp must be 0 or 1, not {sys.argv[16]!r}")
insert_revcomp = sys.argv[16] == "1"
insert_prefix = "" if sys.argv[17] == "-" else sys.argv[17].upper()
if re.search("[^ACGT]", insert_prefix):
    sys.exit(f"insert_prefix must be bases (A, C, G, T) or '-', not {sys.argv[17]!r}")

segs = load_gfa_segments(gfa)
bits = bit_names(segs)
n_bits = len(bits)
flank2 = segs["SPACER2"][-flank_len:]
flank3 = segs["SPACER3"][:flank_len]
max_ed = int(max_flank_err * flank_len)
for name in ("SPACER2", "SPACER3"):
    if len(segs[name]) < flank_len:
        sys.exit(f"{name} is {len(segs[name])} nt long, shorter than flank_len ({flank_len}). "
                 f"Lower flank_len or lengthen {name} in the graph")
# insert_prefix lies inside a flank, so the graph holds these bases next to the insert
if insert_revcomp and not segs["SPACER3"].startswith(revcomp(insert_prefix)):
    sys.exit(f"insert_prefix {insert_prefix}: with insert_revcomp=1 SPACER3 must start with the reverse "
             f"complement of these bases ({revcomp(insert_prefix)}), but it starts with "
             f"{segs['SPACER3'][:len(insert_prefix)]}. Give the prefix as written in the library")
if not insert_revcomp and not segs["SPACER2"].endswith(insert_prefix):
    sys.exit(f"insert_prefix {insert_prefix}: with insert_revcomp=0 SPACER2 must end with these bases, "
             f"but it ends with {segs['SPACER2'][-len(insert_prefix):]}")
seg_re = re.compile(r"([<>])([^<>]+)")
bit_re = re.compile(r"BIT(\d+)(ON|OFF)$")

# ---- best GAF line per read: most bit segments, then most matching bases
best = {}
with open(gaf) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        name, path = f[0].split()[0], f[5]
        matches, block = int(f[9]), max(int(f[10]), 1)
        nb = path.count("BIT")
        key = (nb, matches)
        if name not in best or key > best[name][0]:
            best[name] = (key, path, matches / block)


def call_barcode(path):
    items = seg_re.findall(path)
    dirs = {d for d, _ in items}
    if len(dirs) != 1:
        return "mixed_orientation", None, None
    reverse = dirs == {"<"}
    names = [n for _, n in items]
    if "UPSTREAM" not in names or "SPACER2" not in names:
        return "incomplete_barcode", None, reverse
    state = {}
    for n in names:
        m = bit_re.match(n)
        if m:
            b = int(m.group(1))
            if b in state:
                return "incomplete_barcode", None, reverse
            state[b] = "1" if m.group(2) == "ON" else "0"
    if len(state) != n_bits:
        return "incomplete_barcode", None, reverse
    return "ok", "".join(state[b] for b in bits), reverse


def extract_insert(seq):
    h2 = find_flank(seq, flank2)
    if h2 is None or h2[0] > max_ed:
        return None, None, None
    start = h2[2] + 1
    h3 = find_flank(seq, flank3, start, start + insert_max + 2 * flank_len)
    if h3 is None or h3[0] > max_ed:
        return None, h2[0], None
    ins = seq[start:h3[1]]
    if not (insert_min <= len(ins) <= insert_max):
        return None, h2[0], h3[0]
    if insert_revcomp:
        ins = revcomp(ins)
    return insert_prefix + ins, h2[0], h3[0]


lib = Library(lib_csv)
n_other = sum(not s.startswith(insert_prefix) for s in lib.seqs)
if n_other:
    note = (f"insert_prefix {insert_prefix}: {n_other} of {len(lib.seqs)} library sequences do not start "
            "with these bases")
    if 2 * n_other > len(lib.seqs):
        sys.exit(note)
    print("WARNING: " + note, file=sys.stderr)
counts = collections.Counter()
cols = ["read_id", "run", "chunk", "read_len", "status", "orient", "identity", "barcode",
        "flank2_ed", "flank3_ed", "insert_len", "insert", "top_hits"]
with gzip.open(out_path, "wt", compresslevel=3) as out:
    out.write("\t".join(cols) + "\n")
    for rid, seq in read_fastq(fq):
        row = dict.fromkeys(cols, "")
        row.update(read_id=rid, run=run, chunk=chunk, read_len=len(seq))
        if rid not in best:
            row["status"] = "no_alignment"
        else:
            _, path, ident = best[rid]
            row["identity"] = f"{ident:.4f}"
            if ident < min_identity:
                row["status"] = "low_identity"
            else:
                status, barcode, reverse = call_barcode(path)
                row["status"] = status
                if reverse is not None:
                    row["orient"] = "-" if reverse else "+"
                if status == "ok":
                    row["barcode"] = barcode
                    fwd = revcomp(seq) if reverse else seq
                    ins, e2, e3 = extract_insert(fwd)
                    row["flank2_ed"] = "" if e2 is None else e2
                    row["flank3_ed"] = "" if e3 is None else e3
                    if ins is None:
                        row["status"] = "no_insert"
                    else:
                        row["insert_len"] = len(ins)
                        row["insert"] = ins
                        hits = lib.best_matches(ins, top_k, max_candidates)
                        row["top_hits"] = ",".join(f"{c}:{d}" for c, d in hits)
        counts[row["status"]] += 1
        out.write("\t".join(str(row[c]) for c in cols) + "\n")

with open(stats_path, "w") as fh:
    fh.write("run\tchunk\tmetric\tvalue\n")
    for k in ("ok", "no_insert", "no_alignment", "low_identity", "incomplete_barcode", "mixed_orientation"):
        fh.write(f"{run}\t{chunk}\tstatus_{k}\t{counts.get(k, 0)}\n")
