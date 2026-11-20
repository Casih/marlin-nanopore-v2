"""Check the reference graph and write a normalised copy of it.

usage: fix_gfa.py in.gfa out.gfa

The input may have CRLF line endings, fields separated by spaces, empty lines and sequences in
lower case. The copy has LF line endings, one TAB between fields, sequences in upper case and
no empty lines. It keeps only the first six fields of an L line.

The graph must have
  * the segment UPSTREAM (plasmid backbone before the barcode)
  * the segments BIT<i>ON and BIT<i>OFF for every bit i, counted from 0 without a gap
  * the segments SPACER2 and SPACER3 (the insert is cut out of a read between the end of SPACER2
    and the start of SPACER3)
  * sequences made of the letters A, C, G, T and N or of other IUPAC codes
  * every sequence on one line and without blanks
  * every segment name on one S line only
  * links (L lines) only between segments that exist
  * at least one link to and one link from each of the segments BIT<i>ON and BIT<i>OFF
  * at least 3 fields on every S line and 6 on every L line
Otherwise the script names the problem, writes nothing and exits with status 1.

If BIT<i>ON and BIT<i>OFF are not linked from the same segments and to the same segments, the
script prints a warning and still writes the copy. A read that needs a missing link is called
with a wrong bit.

On success it prints the number of segments, links and bits.
"""
import sys

from common import bit_names

# segments the pipeline finds by name, besides the bits
REQUIRED = {
    "UPSTREAM": "plasmid backbone before the barcode",
    "SPACER2": "sequence before the variant",
    "SPACER3": "sequence after the variant",
}
BASES = set("ACGTNRYKMSWBDHV")  # A, C, G, T, N and the other IUPAC codes

src, dst = sys.argv[1], sys.argv[2]

segs, links, out = {}, [], []
before, after = {}, {}  # segment -> the segments it is linked from, the segments it is linked to
with open(src, encoding="utf-8-sig", newline="") as fh:  # utf-8-sig drops a byte order mark
    for n, raw in enumerate(fh, 1):
        line = raw.replace("\r", "").strip()
        if not line:
            continue
        f = line.split()  # splits on tabs AND spaces
        if f[0] == "H":
            out.append("\t".join(f))
        elif f[0] == "S":
            if len(f) < 3:
                sys.exit(f"line {n}: S line with fewer than 3 fields: {line[:60]!r}")
            if set(f[2].upper()) - BASES:
                sys.exit(f"line {n}: the sequence of segment {f[1]} holds characters that are not bases: "
                         f"{''.join(sorted(set(f[2].upper()) - BASES))}")
            if len(f) > 3 and not set(f[3].upper()) - BASES:  # bases where a tag belongs
                sys.exit(f"line {n}: the sequence of segment {f[1]} holds a blank: write it without blanks")
            if f[1] in segs:
                sys.exit(f"line {n}: segment {f[1]} is defined twice")
            segs[f[1]] = f[2].upper()
            out.append("\t".join(["S", f[1], f[2].upper()] + f[3:]))
        elif f[0] == "L":
            if len(f) < 6:
                sys.exit(f"line {n}: L line with fewer than 6 fields: {line[:60]!r}")
            links.append((f[1], f[3]))
            if f[2] + f[4] in ("++", "--"):  # 'L b - a -' is the link 'L a + b +' on the other strand
                a, b = (f[1], f[3]) if f[2] == "+" else (f[3], f[1])
                after.setdefault(a, set()).add(b)
                before.setdefault(b, set()).add(a)
            out.append("\t".join(f[:6]))
        elif len(f[0]) > 1 and not set(f[0].upper()) - BASES:
            sys.exit(f"line {n} starts with bases ({f[0][:30]!r}): write every sequence on one line")
        else:
            out.append("\t".join(f))

missing = [a for l in links for a in l if a not in segs]
if missing:
    sys.exit(f"links refer to unknown segments: {sorted(set(missing))}")
bits = bit_names(segs)
if not bits:
    sys.exit(f"{src} has no segment BIT<i>ON or BIT<i>OFF")
if bits != list(range(len(bits))):
    sys.exit(f"the bits must be numbered from 0 without a gap, found {bits}")
for b in bits:
    for state in ("ON", "OFF"):
        if f"BIT{b}{state}" not in segs:
            sys.exit(f"missing segment BIT{b}{state}")
for name, role in REQUIRED.items():
    if name not in segs:
        sys.exit(f"missing segment {name} ({role})")
# a read can take either state of a bit only if the two segments have the same links
for b in bits:
    on, off = f"BIT{b}ON", f"BIT{b}OFF"
    for word, linked in (("from", before), ("to", after)):
        for name in (on, off):
            if name not in linked:
                sys.exit(f"{name} is not linked {word} any segment")
        if linked[on] != linked[off]:
            print(f"WARNING: {on} and {off} are not linked {word} the same segments ({sorted(linked[on])} "
                  f"and {sorted(linked[off])}). A read that needs a missing link is called with a wrong bit.",
                  file=sys.stderr)

with open(dst, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out) + "\n")

print(f"{len(segs)} segments, {len(links)} links, {len(bits)} bits -> {dst}")
