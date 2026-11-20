"""Shared helpers: GFA parsing, library loading and k-mer index, FASTQ I/O, alignment utilities."""
import collections
import gzip
import re
import sys

import edlib

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def open_text(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def read_fastq(path):
    """Yield (read_id, seq). Read ID = header up to the first whitespace (dorado tags dropped)."""
    with open_text(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().rstrip("\r\n")
            fh.readline()
            fh.readline()
            yield header[1:].split()[0], seq


# ---------------------------------------------------------------- GFA

def load_gfa_segments(path):
    """Return {segment name: sequence in upper case}. Tolerates CRLF line endings and fields separated by spaces."""
    segs = {}
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            parts = line.split()
            if parts and parts[0] == "S":
                segs[parts[1]] = parts[2].upper()
    return segs


def bit_names(segs):
    """Sorted list of bit indices present in the graph (BIT<i>ON / BIT<i>OFF)."""
    idx = set()
    for name in segs:
        m = re.fullmatch(r"BIT(\d+)(ON|OFF)", name)
        if m:
            idx.add(int(m.group(1)))
    return sorted(idx)


# ---------------------------------------------------------------- library

def read_library(csv_path):
    """Read the library CSV. Returns (table, seqs, ids).

    table: DataFrame, every column as text, columns named 'Unnamed: ...' dropped
    seqs:  list of sequences in row order, stripped and upper cased
    ids:   list of variant IDs as text (column 'variant_id', or the row number if absent)
    """
    import pandas as pd

    # every cell stays text: an ID is never parsed as a number or as a missing value
    try:
        table = pd.read_csv(csv_path, dtype=str, keep_default_na=False)
    except UnicodeDecodeError as err:
        raise ValueError(f"library CSV {csv_path} is not UTF-8 text ({err}); save it as UTF-8") from None
    table = table.drop(columns=[c for c in table.columns if c.startswith("Unnamed: ")])
    if "sequence" not in table.columns:
        raise ValueError(f"library CSV needs a 'sequence' column; {csv_path} has the columns {list(table.columns)}")
    seqs = [s.strip().upper() for s in table["sequence"]]
    if not seqs:
        raise ValueError(f"library CSV {csv_path} has no rows")
    # the table carries the same cleaned sequences as `seqs`
    table["sequence"] = pd.Series(seqs, index=table.index, dtype=str)
    if "variant_id" in table.columns:
        ids = [str(x) for x in table["variant_id"]]
    else:
        ids = [str(i) for i in range(len(seqs))]
    return table, seqs, ids


class Library:
    """Variant library with a k-mer index for candidate lookup."""

    def __init__(self, csv_path, k=11, max_kmer_occ=500):
        self.df, self.seqs, self.names = read_library(csv_path)
        self.k = k
        index = collections.defaultdict(list)
        for i, s in enumerate(self.seqs):
            for kmer in {s[j:j + k] for j in range(len(s) - k + 1)}:
                index[kmer].append(i)
        # k-mers that occur in more than max_kmer_occ variants are left out to keep the search fast.
        # A variant without a k-mer in the index is never a candidate, so it is never called.
        self.index = {km: v for km, v in index.items() if len(v) <= max_kmer_occ}

        def warn(rows, text):
            if rows:
                print(f"WARNING: {len(rows)} of {len(self.seqs)} library variants {text}. "
                      f"First: row {rows[0]}, variant_id {self.names[rows[0]]}.", file=sys.stderr)

        warn([i for i, s in enumerate(self.seqs) if re.search("[^ACGT]", s)],
             "hold characters other than A, C, G and T, which match no base of a read")
        first = {}
        warn([i for i, s in enumerate(self.seqs) if s and first.setdefault(s, i) != i],
             "repeat the sequence of an earlier row and cannot be told apart from it")
        indexed = set()
        for rows in self.index.values():
            indexed.update(rows)
        warn([i for i in range(len(self.seqs)) if i not in indexed],
             f"can never be called: they are shorter than {k} nt or have no {k}-mer that occurs in at most "
             f"{max_kmer_occ} variants. Their barcodes are called as another variant or get no call")

    def candidates(self, seqs, max_candidates=300):
        """Row numbers (variant_idx) of the variants that share the most k-mers with the sequences in `seqs`,
        at most max_candidates. Only the given strand is searched: the caller orients the insert first."""
        counts = collections.Counter()
        k = self.k
        for s in seqs:
            seen = set()
            for j in range(len(s) - k + 1):
                kmer = s[j:j + k]
                if kmer in seen:
                    continue
                seen.add(kmer)
                for c in self.index.get(kmer, ()):
                    counts[c] += 1
        return [c for c, _ in counts.most_common(max_candidates)]

    def best_matches(self, insert, top_k=5, max_candidates=300):
        """Search for one read: global edit distance of `insert` to its candidates.
        Returns a list of (variant_idx, distance), closest first, at most top_k."""
        cands = self.candidates([insert], max_candidates)
        results = []
        bound = -1
        for c in cands:
            # a bound speeds edlib up; keep it loose enough to still fill top_k
            r = edlib.align(insert, self.seqs[c], mode="NW", task="distance", k=bound)
            d = r["editDistance"]
            if d < 0:
                continue
            results.append((c, d))
            if len(results) >= top_k:
                results.sort(key=lambda x: x[1])
                results = results[:top_k]
                bound = results[-1][1]
        results.sort(key=lambda x: x[1])
        return results[:top_k]


def edit_distance(a, b, cap=-1):
    """Global edit distance; returns cap+1 if distance exceeds cap (cap>=0)."""
    d = edlib.align(a, b, mode="NW", task="distance", k=cap)["editDistance"]
    if d < 0:
        return cap + 1
    return d


def find_flank(read, flank, start=0, end=None):
    """Align `flank` as an infix of read[start:end]. Returns (edit_dist, abs_start, abs_end_inclusive) or None."""
    region = read[start:end]
    if len(region) < len(flank) // 2:
        return None
    r = edlib.align(flank, region, mode="HW", task="locations")
    if r["editDistance"] < 0 or not r["locations"]:
        return None
    s, e = r["locations"][0]
    return r["editDistance"], start + s, start + e
