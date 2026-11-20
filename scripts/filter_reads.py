"""Filter a FASTQ chunk by read length and strip header tags down to the read ID.

usage: filter_reads.py in.fastq[.gz] out.fastq.gz stats.tsv run chunk min_len max_len
Reads of min_len to max_len nt are kept, both limits included. The input must hold records of four
lines. Blank lines between records are skipped; anything else stops the script with a message.
Stats: the counts reads_basecalled, too_short, too_long and length_pass, and a histogram of the
lengths of all reads. lenbin_<start> counts the reads of <start> to <start> + 49 nt; the last bin,
lenbin_20000, counts every read of 20,000 nt or more. The histogram shows what another length
window would keep.
"""
import collections
import gzip
import sys

from common import open_text

src, dst, stats_path, run, chunk = sys.argv[1:6]
min_len, max_len = int(sys.argv[6]), int(sys.argv[7])

n_in = n_short = n_long = n_out = 0
hist = collections.Counter()
with open_text(src) as fh, gzip.open(dst, "wt", compresslevel=3) as out:
    while True:
        h = fh.readline()
        if not h:
            break
        if not h.strip():  # blank line between two records or at the end of the file
            continue
        s = fh.readline()
        plus = fh.readline()
        q = fh.readline()
        if not (h.startswith("@") and h[1:].split() and plus.startswith("+")):
            sys.exit(f"{src}: record {n_in + 1} is not a FASTQ record of four lines, "
                     f"it starts with {h.rstrip()[:40]!r}")
        seq = s.rstrip("\r\n")
        n_in += 1
        L = len(seq)
        hist[min(L // 50 * 50, 20000)] += 1
        if L < min_len:
            n_short += 1
            continue
        if L > max_len:
            n_long += 1
            continue
        n_out += 1
        out.write("@" + h[1:].split()[0] + "\n" + seq + "\n+\n" + q.rstrip("\r\n") + "\n")

with open(stats_path, "w") as fh:
    fh.write("run\tchunk\tmetric\tvalue\n")
    for k, v in (("reads_basecalled", n_in), ("too_short", n_short), ("too_long", n_long), ("length_pass", n_out)):
        fh.write(f"{run}\t{chunk}\t{k}\t{v}\n")
    for b in sorted(hist):
        fh.write(f"{run}\t{chunk}\tlenbin_{b}\t{hist[b]}\n")
