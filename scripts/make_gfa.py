"""Make the reference graph of a plasmid from a FASTA file.

usage: make_gfa.py plasmid.fasta out.gfa [--bits FILE] [--start POS]

plasmid.fasta holds one sequence: one plasmid of the library as it is sequenced, from the first base
after the cut to the last base before it. Write it like this:
  * every bit in the state that this plasmid has, as the ON or as the OFF sequence of the bit
  * exactly one single N at the place of the library variant. The variant may lie on either side of
    the barcode, but not between two bits.
  * two or more N in a row for bases that differ between the plasmids and that the pipeline does not
    read, for example a UMI: as many N as there are such bases. They may lie on either side of the
    barcode too, but not between two bits.
  * no other N, and no letter other than A, C, G, T and N
Lower case, lines of any length and CRLF line endings are accepted, and either strand may be given.

  --bits FILE  the two sequences of every bit: a graph (GFA) with the segments BIT<i>ON and
               BIT<i>OFF, or a FASTA file with sequences of these names. Default: ref.gfa of the
               repository, which holds the 30 bits of the example plasmid. Every bit of the file must
               be in the plasmid. For a plasmid with fewer bits, give a file with its bits only.
  --start POS  for a FASTA that is a circular map and does not start where the plasmid is cut: the
               number of the first base after the cut, counted from 1 in the FASTA as written. The
               molecule then runs from base POS to the end of the FASTA and on from base 1 to the
               base before POS. The cut also decides on which side of the barcode the variant lies in
               the molecule, and with it the direction of the graph.

The pipeline expects the barcode before the variant, so the graph is written in that direction:
  UPSTREAM             the bases before the barcode
  BIT<i>ON, BIT<i>OFF  both sequences of every bit
  SPACER1              the bases between two bits, where there are any. A second such place gets the
                       name SPACER1_2, a third SPACER1_3 and so on.
  SPACER2              the bases between the barcode and the variant
  VARIANT              one N
  SPACER3              the bases after the variant
Every segment is linked to the segment that follows it, and both segments of a bit are linked to
both segments of the next bit. A run of N stays in the segment in which it lies.

When the variant lies on the side of the last bit, the bits run from bit 0 upwards in the graph, as
in ref.gfa. When the variant lies on the side of bit 0, the graph is written on the other strand: the
bits run from the last bit down to bit 0, and the BIT segments hold the reverse complement of the
sequences in the bit file. The pipeline reads the state of a bit from the name of its segment, so it
reports every barcode with bit 0 first for both kinds of graph.

A bit is found only as an exact copy of one of its two sequences. The script names the problem,
writes nothing and exits with status 1 when
  * the FASTA holds no sequence, more than one, or a letter other than A, C, G, T and N
  * a bit is not found, occurs more than once, or lies on the other strand than the other bits
  * the bits do not follow each other in the order of their numbers, or two of them overlap
  * the plasmid has no single N or more than one, or an N lies between two bits
  * no base lies before the barcode, between the barcode and the variant, or after the variant
It prints a line that starts with WARNING and still writes the graph when UPSTREAM, SPACER2 or SPACER3
is shorter than 40 nt, the default of flank_len, and when an N lies within 40 bases of the variant.

On success it prints where every segment lies in the FASTA (base numbers of the FASTA as written,
counted from 1), the barcode of the plasmid, the length of the molecule without the variant, the
bases next to the variant, and how the settings of config.yaml relate to the FASTA.
"""
import argparse
import os
import re
import sys

import edlib

from common import bit_names, revcomp

FLANK_LEN = 40  # default of the config key flank_len
STATES = ("OFF", "ON")  # the order in which the two segments of a bit are written

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("fasta", metavar="plasmid.fasta")
ap.add_argument("out", metavar="out.gfa")
ap.add_argument("--bits", metavar="FILE")
ap.add_argument("--start", type=int, default=1, metavar="POS")
a = ap.parse_args()
bits_path = a.bits or os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ref.gfa"))


def read_lines(path):
    """The lines of a text file that are not empty, without the white space around them."""
    try:
        with open(path, encoding="utf-8-sig") as fh:  # utf-8-sig drops a byte order mark
            return [line.strip() for line in fh if line.strip()]
    except OSError as err:
        sys.exit(f"cannot read {path}: {err.strerror}")
    except UnicodeDecodeError:
        sys.exit(f"{path} is not a text file. Give a FASTA file, not the file of a plasmid editor")


def read_fasta(path, lines):
    """[(name, sequence)] of the lines of a FASTA file. Blanks inside a sequence are dropped and the
    letters are upper cased. The name is the first word of the header line."""
    records = []
    for line in lines:
        if line.startswith(">"):
            records.append([(line[1:].split() or [""])[0], []])
        elif not records:
            sys.exit(f"{path} is not a FASTA file: its first line must start with '>'")
        else:
            records[-1][1].append("".join(line.split()).upper())
    return [(name, "".join(parts)) for name, parts in records]


# ---------------------------------------------------------------- the two sequences of every bit
lines = read_lines(bits_path)
if lines and lines[0].startswith(">"):
    named = read_fasta(bits_path, lines)
else:  # a graph: the S lines, with tabs or blanks between the fields
    named = [(f[1], f[2].upper()) for f in map(str.split, lines) if f[0] == "S" and len(f) > 2]
bit_seqs = {}
for name, seq in named:
    if re.fullmatch(r"BIT\d+(ON|OFF)", name):
        if name in bit_seqs:
            sys.exit(f"{bits_path} holds {name} twice")
        bit_seqs[name] = seq
bits = bit_names(bit_seqs)
if not bits:
    sys.exit(f"{bits_path} holds no sequence with the name BIT<i>ON or BIT<i>OFF. Give the two sequences "
             "of every bit with --bits")
if bits != list(range(len(bits))):
    sys.exit(f"{bits_path}: the bits must be numbered from 0 without a gap, found {bits}")
for i in bits:
    for state in STATES:
        seq = bit_seqs.get(f"BIT{i}{state}")
        if seq is None:
            sys.exit(f"{bits_path} lacks BIT{i}{state}")
        if not seq or re.search("[^ACGT]", seq):
            sys.exit(f"{bits_path}: the sequence of BIT{i}{state} must be made of the letters A, C, G and T")
    if bit_seqs[f"BIT{i}ON"] == bit_seqs[f"BIT{i}OFF"]:
        sys.exit(f"{bits_path}: BIT{i}ON and BIT{i}OFF have the same sequence")

# ---------------------------------------------------------------- the plasmid
records = read_fasta(a.fasta, read_lines(a.fasta))
if len(records) != 1:
    sys.exit(f"{a.fasta} holds {len(records)} sequences" + (f" ({', '.join(r[0] for r in records[:5])}"
             f"{', ...' if len(records) > 5 else ''})" if records else "")
             + ". Give a FASTA file with one sequence: one plasmid of the library")
plasmid_name, fasta_seq = records[0]
n = len(fasta_seq)
if not n:
    sys.exit(f"the sequence of {a.fasta} is empty")
other = sorted(set(fasta_seq) - set("ACGTN"))
if other:
    first = min(fasta_seq.index(c) for c in other)
    sys.exit(f"{a.fasta} holds characters other than A, C, G, T and N: {' '.join(other)} (the first is "
             f"{fasta_seq[first]} at base {first + 1}). Write one N at the variant, two or more N for bases "
             "that differ between the plasmids, and A, C, G or T everywhere else")
if not 1 <= a.start <= n:
    sys.exit(f"--start must be a base number of the plasmid, 1 to {n}, not {a.start}")
shift = a.start - 1
# The molecule. It is reverse complemented below when the bits lie on the other strand, and once more
# when the variant lies before the barcode. `flipped` says whether it is the reverse complement of the FASTA.
mol = fasta_seq[shift:] + fasta_seq[:shift]
flipped = False
CIRCULAR = ("If the FASTA is a circular map that does not start where the plasmid is cut, give --start the "
            "number of the first base after the cut")


def where(start, end, flip=None):
    """Bases start to end-1 of the molecule (counted from 0) as base numbers of the FASTA as written
    (counted from 1). A stretch that crosses the end of the FASTA is given in two parts."""
    lo, hi = (n - end, n - 1 - start) if (flipped if flip is None else flip) else (start, end - 1)
    lo, hi = (lo + shift) % n + 1, (hi + shift) % n + 1
    if lo == hi:
        return f"base {lo}"
    if lo < hi:
        return f"bases {lo} to {hi}"
    return f"bases {lo} to {n} and 1 to {hi}"


def find_all(pattern, text):
    """Start of every copy of pattern in text, also of copies that overlap."""
    starts, i = [], text.find(pattern)
    while i >= 0:
        starts.append(i)
        i = text.find(pattern, i + 1)
    return starts


def bit_hits(text):
    """[(bit, state, start, end)] of every copy of a bit sequence in text, in the order of the bits."""
    return [(i, state, p, p + len(bit_seqs[f"BIT{i}{state}"]))
            for i in bits for state in STATES for p in find_all(bit_seqs[f"BIT{i}{state}"], text)]


def listed(hits, flip):
    """Up to five hits as text."""
    return ", ".join(f"BIT{i}{state} at {where(p, q, flip)}" for i, state, p, q in hits[:5]) \
        + (" and others" if len(hits) > 5 else "")


def run_list(some):
    """Runs of N as text."""
    return ", ".join(f"{q - p} N at {where(p, q)}" for p, q in some)


# ---------------------------------------------------------------- find the bits, choose the strand
fwd, rev = bit_hits(mol), bit_hits(revcomp(mol))
if fwd and rev:
    sys.exit(f"the bits lie on both strands of the plasmid: {len(fwd)} on the strand of the FASTA "
             f"({listed(fwd, False)}) and {len(rev)} on the opposite strand ({listed(rev, True)}). "
             "All bits must lie on one strand")
if not fwd and not rev:
    sys.exit(f"none of the {2 * len(bits)} bit sequences of {bits_path} occurs in {a.fasta}. The script needs "
             "an exact copy of the ON or of the OFF sequence of every bit. Give the bit sequences of this "
             "plasmid with --bits")
if rev:  # from here on the molecule is on the strand on which the bits read as in the bit file
    flipped, mol = True, revcomp(mol)
found = {}  # bit -> [(state, start, end)]
for i, state, p, q in rev or fwd:
    found.setdefault(i, []).append((state, p, q))

missing = [i for i in bits if i not in found]
if missing:
    i = missing[0]
    text = (f"the plasmid lacks {len(missing)} of the {len(bits)} bits of {bits_path}: "
            + ", ".join(f"BIT{j}" for j in missing[:10]) + (" and others" if len(missing) > 10 else "")
            + ". The script needs an exact copy of the ON or of the OFF sequence of every bit.")
    across = []  # the states of the bit that lie across the end of the molecule
    close = []  # the best place of each state of the bit in the molecule: (differences, state, (start, end))
    for state in STATES:
        seq = bit_seqs[f"BIT{i}{state}"]
        if seq in mol[len(mol) - len(seq) + 1:] + mol[:len(seq) - 1]:  # its last bases, then its first bases
            across.append(state)
        r = edlib.align(seq, mol, mode="HW", task="locations")
        close.append((r["editDistance"], state, r["locations"][0]))
    best = min(close, key=lambda x: x[0])
    if across:
        text += (f" BIT{i}{across[0]} lies across the end of the molecule, so the molecule starts inside the "
                 f"barcode. {CIRCULAR}")
    else:
        near = [j for j in (i - 1, i + 1) if j in found]
        if near:
            text += f" BIT{near[0]} lies at {where(*found[near[0]][0][1:])}."
        if best[0] <= 3:
            text += (f" The closest match of BIT{i} is BIT{i}{best[1]} with {best[0]} "
                     f"difference{'s' if best[0] > 1 else ''}, at {where(best[2][0], best[2][1] + 1)}.")
        if missing == bits[missing[0]:] and missing[0] > 0:
            text += (f" If the plasmid has only the bits 0 to {missing[0] - 1}, give --bits a file with these "
                     "bits only")
    sys.exit(text.rstrip("."))
for i in bits:
    if len(found[i]) > 1:
        sys.exit(f"BIT{i} occurs {len(found[i])} times in the plasmid: "
                 + ", ".join(f"BIT{i}{state} at {where(p, q)}" for state, p, q in found[i])
                 + ". Every bit must occur once, in one state")
place = {i: found[i][0] for i in bits}  # bit -> (state, start, end)
along = sorted(bits, key=lambda i: place[i][1])  # the bits in the order in which the molecule holds them
for x, y in zip(along, along[1:]):
    if place[y][1] < place[x][2]:
        sys.exit(f"BIT{x} ({where(*place[x][1:])}) and BIT{y} ({where(*place[y][1:])}) overlap in the plasmid")
if along != bits and along != bits[::-1]:
    x, y = next((x, y) for x, y in zip(along, along[1:]) if abs(x - y) != 1)
    sys.exit(f"the bits do not follow each other in the order of their numbers: BIT{y} "
             f"({where(*place[y][1:])}) follows BIT{x} ({where(*place[x][1:])}). {CIRCULAR}")

# ---------------------------------------------------------------- the variant and the other N
block_start, block_end = place[along[0]][1], place[along[-1]][2]  # the barcode: first bit to last bit
runs = [(m.start(), m.end()) for m in re.finditer("N+", mol)]
single = [r for r in runs if r[1] - r[0] == 1]
if not single:
    sys.exit("no single N in the plasmid. Mark the place of the variant with exactly one N"
             + (f". The plasmid has {run_list(runs)}, and two or more N in a row stand for bases that differ "
                "between the plasmids" if runs else ""))
if len(single) > 1:
    sys.exit(f"{len(single)} single N in the plasmid ({run_list(single)}). Only the variant is marked with a "
             "single N. At the other places write the base, or two or more N for bases that differ between "
             "the plasmids")
between = [r for r in runs if block_start < r[0] < block_end]
if single[0] in between:
    sys.exit(f"the single N of the variant lies between the bits ({where(*single[0])}). The variant must lie "
             "before or after the barcode")
if between:
    sys.exit(f"N between the bits ({run_list(between)}). N may stand before or after the barcode only")
var = single[0][0]
turned = var < block_start  # the variant lies before the barcode: write the graph on the other strand
if turned:
    size = len(mol)
    mol, flipped = revcomp(mol), not flipped
    place = {i: (state, size - end, size - start) for i, (state, start, end) in place.items()}
    along = along[::-1]
    runs = [(size - q, size - p) for p, q in reversed(runs)]
    var, block_start, block_end = size - 1 - var, size - block_end, size - block_start
bit_text = {name: revcomp(seq) if turned else seq for name, seq in bit_seqs.items()}  # as the graph holds them
upstream, spacer2, spacer3 = mol[:block_start], mol[block_end:var], mol[var + 1:]
if not upstream:
    sys.exit("the molecule has no base on the side of the barcode that is away from the variant. The pipeline "
             "needs bases there (the segment UPSTREAM). " + CIRCULAR)
if not spacer2:
    sys.exit("the variant lies next to the barcode without a base between them. The pipeline needs bases there "
             "(the segment SPACER2), because it finds the variant between two flanks")
if not spacer3:
    sys.exit("the molecule ends with the variant. The pipeline needs bases on that side of the variant too (the "
             "segment SPACER3), because it finds the variant between two flanks. " + CIRCULAR)


def n_inside(start, end):
    """The runs of N inside a stretch of the molecule, as text."""
    return run_list([r for r in runs if start <= r[0] and r[1] <= end])


# ---------------------------------------------------------------- segments and links
# `columns` holds the molecule from left to right: one list per place, with the segments a read can
# take there. `table` holds the rows of the report: name, start and end in the molecule, note.
columns = [[("UPSTREAM", upstream)]]
table = [["UPSTREAM", 0, block_start, n_inside(0, block_start)]]
gaps = 0
for k, i in enumerate(along):
    state, start, end = place[i]
    if k and start > place[along[k - 1]][2]:  # bases between two bits
        gaps += 1
        name, gap_start = "SPACER1" if gaps == 1 else f"SPACER1_{gaps}", place[along[k - 1]][2]
        columns.append([(name, mol[gap_start:start])])
        table.append([name, gap_start, start, ""])
    columns.append([(f"BIT{i}{s}", bit_text[f"BIT{i}{s}"]) for s in STATES])
    if table[-1][0].startswith("BIT"):  # one row for bits that follow each other directly
        table[-1][0] = table[-1][0].split(" to ")[0] + f" to BIT{i}"
        table[-1][2] = end
    else:
        table.append([f"BIT{i}", start, end, ""])
columns += [[("SPACER2", spacer2)], [("VARIANT", "N")], [("SPACER3", spacer3)]]
table += [["SPACER2", block_end, var, n_inside(block_end, var)], ["VARIANT", var, var + 1, ""],
          ["SPACER3", var + 1, len(mol), n_inside(var + 1, len(mol))]]

# the segments of this plasmid, joined in order, must give the molecule back
absent = {f"BIT{i}{'ON' if place[i][0] == 'OFF' else 'OFF'}" for i in bits}  # the states it does not have
if "".join(seq for column in columns for name, seq in column if name not in absent) != mol:
    sys.exit("internal error: the segments do not add up to the plasmid. Nothing was written")

out_lines = ["H\tVN:Z:1.0"]
out_lines += [f"S\t{name}\t{seq}" for column in columns for name, seq in column]
links = [(x, y) for left, right in zip(columns, columns[1:]) for x, _ in left for y, _ in right]
out_lines += [f"L\t{x}\t+\t{y}\t+\t0M" for x, y in links]

if os.path.exists(a.out) and os.path.samefile(a.out, a.fasta):
    sys.exit(f"{a.out} is the FASTA file itself: give another name for the graph")
with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out_lines) + "\n")

# ---------------------------------------------------------------- report
for name, seq, need in (("UPSTREAM", upstream, "a read gets a barcode only when its alignment reaches UPSTREAM"),
                        ("SPACER2", spacer2, "set flank_len in config.yaml to its length or lower"),
                        ("SPACER3", spacer3, "set flank_len in config.yaml to its length or lower")):
    if len(seq) < FLANK_LEN:
        print(f"WARNING: {name} is {len(seq)} nt long, shorter than {FLANK_LEN} nt: {need}.", file=sys.stderr)
close_n = [r for r in runs if r[0] != var and r[1] > var - FLANK_LEN and r[0] <= var + FLANK_LEN]
if close_n:
    print(f"WARNING: N within {FLANK_LEN} bases of the variant ({run_list(close_n)}). The pipeline finds the "
          f"variant between the {FLANK_LEN} bases before it and the {FLANK_LEN} bases after it (flank_len), and "
          "an N counts as an error there.", file=sys.stderr)

print(f"plasmid  {plasmid_name or '(no name)'}, {n} nt, from {a.fasta}")
if shift:
    print(f"start    the molecule starts at base {a.start} of the FASTA (--start)")
print("strand   " + ("the graph is the reverse complement of the FASTA, so the base numbers below fall"
                     if flipped else "the graph is on the strand of the FASTA"))
print(f"bits     {len(bits)}, sequences from {a.bits or 'ref.gfa of the repository'}")
if len(bits) > 1:
    print(f"order    the graph runs from BIT{along[0]} to BIT{along[-1]}, because the variant lies on the side of "
          f"BIT{along[-1]}")
if turned:
    print("         its BIT segments hold the reverse complement of the sequences in the bit file")
print("barcode  " + "".join("1" if place[i][0] == "ON" else "0" for i in bits) + " in this plasmid, bit 0 first")
print()
rows = [("segment", "length", "place in the FASTA", "")] \
    + [(name, str(end - start), where(start, end), note) for name, start, end, note in table]
width = [max(len(r[k]) for r in rows) for k in range(3)]
for r in rows:
    print(f"{r[0]:<{width[0]}}  {r[1]:>{width[1]}}  {r[2]:<{width[2]}}  {r[3]}".rstrip())
print()
print(f"molecule without the variant: {len(mol) - 1:,} nt")
print(f"SPACER2 ends with    ...{spacer2[-20:]}")
print(f"SPACER3 starts with  {spacer3[:20]}...")
print()
same, opposite = ("true", "false") if flipped else ("false", "true")
print(f"""For config.yaml (insert_revcomp and insert_prefix refer to the strand of the graph):
  gfa: {a.out}
  min_readlength and max_readlength: a window around {len(mol) - 1:,} nt plus the length of the variants
  insert_revcomp: {same} if the library CSV is written on the strand of this FASTA, {opposite} if it is
    written on the opposite strand
  insert_prefix: "" if the N stands for every base of a library sequence. If the first bases of
    every library sequence are written out next to the N, give these bases as written in the library
""")
print(f"{sum(len(c) for c in columns)} segments, {len(links)} links, {len(bits)} bits -> {a.out}")
