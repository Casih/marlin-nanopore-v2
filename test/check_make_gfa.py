"""Check scripts/make_gfa.py: FASTA files that must give a known graph, and FASTA files that it must refuse.

usage: check_make_gfa.py work_dir

Part 1, variant on the side of the last bit. FASTA files of the plasmid in ref.gfa must give ref.gfa
back, byte for byte, and the report must name the places of the N as they are in the FASTA as written:

  examples/example_plasmid.fasta
  the plasmid with all bits OFF, with all bits ON and with random bits
  in lower case, with lines of 60 letters, CRLF line endings, a byte order mark and an empty line
  as the reverse complement
  as a circular map that starts at five other bases, with --start
  as a circular map that is reverse complemented too, with --start
  with the bit sequences given as a FASTA file (--bits)

Part 2, variant on the side of bit 0. The same segments are put together the other way round: the
single N, then the bases up to bit 0, the 30 bits, and the bases after the last bit with their run of
20 N. The graph must be written on the other strand: it must run from BIT29 down to BIT0, its BIT
segments must hold the reverse complement of the bit sequences, and for 200 random barcodes the path
that a barcode takes through the graph must spell the reverse complement of the plasmid with that
barcode. A barcode is read by bit number here, as scripts/parse_reads.py reads it. The reverse
complement of the FASTA, a circular map of it and the graph itself as --bits must give the same graph.

Part 3 gives the script a plasmid of another design, with the variant on either side: 10 bits of 12
to 18 nt, bases between bits 2 and 3 and between bits 6 and 7, and a run of 6 N. The check walks every
path of the graph from the first segment to the last, and the paths must spell the molecules of all
1,024 barcodes and nothing else. scripts/fix_gfa.py must accept both graphs without a warning.

Part 4 gives the script files that it must refuse: with exit status 1, with the expected words in
the message, and without writing or changing the graph. Part 5 checks the warnings for a short
SPACER3 and for an N next to the variant, and a run of N far from the variant, which gives none.

The files are written to work_dir. The last line is `MAKE_GFA PASSED` or `MAKE_GFA FAILED: <reason>`,
and the exit status is 1 after a failure.
"""
import itertools
import os
import random
import re
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
repo = os.path.normpath(os.path.join(here, ".."))
sys.path.insert(0, os.path.join(repo, "scripts"))
from common import load_gfa_segments, revcomp  # noqa: E402

if len(sys.argv) != 2:
    sys.exit(f"check_make_gfa.py takes 1 argument, {len(sys.argv) - 1} given\n\n{__doc__}")
work = sys.argv[1]
os.makedirs(work, exist_ok=True)
script = os.path.join(repo, "scripts", "make_gfa.py")
ref_path = os.path.join(repo, "ref.gfa")
with open(ref_path, "rb") as fh:
    ref = fh.read()
segs = load_gfa_segments(ref_path)
rng = random.Random(3)
n_cases = 0
BIT = re.compile(r"BIT(\d+)(ON|OFF)")


def fail(reason):
    print(f"MAKE_GFA FAILED: {reason}")
    sys.exit(1)


def barcode_bits(states, seg=segs):
    """The barcode of ref.gfa with these states: bit 0 to bit 29, with SPACER1 after bit 14."""
    parts = []
    for i, s in enumerate(states):
        parts.append(seg[f"BIT{i}{'ON' if s == '1' else 'OFF'}"])
        if i == 14:
            parts.append(seg["SPACER1"])
    return "".join(parts)


def plasmid(states, variant="N", **other):
    """The molecule of ref.gfa with these bits. `other` replaces segments by name."""
    seg = {**segs, **other}
    return seg["UPSTREAM"] + barcode_bits(states, seg) + seg["SPACER2"] + variant + seg["SPACER3"]


def turned_plasmid(states):
    """The segments of ref.gfa put together with the variant on the side of bit 0."""
    return revcomp(segs["SPACER3"]) + "N" + revcomp(segs["SPACER2"]) + barcode_bits(states) + revcomp(segs["UPSTREAM"])


def run(name, seq, *options, text=None, keep=None):
    """Write work_dir/<name>.fasta and run make_gfa.py on it. Returns (exit status, stdout, stderr, path
    of the graph). `text` is the whole file when the sequence alone does not describe it, and `keep`
    is written to the path of the graph before the run."""
    global n_cases
    n_cases += 1
    fasta, out = os.path.join(work, name + ".fasta"), os.path.join(work, name + ".gfa")
    if os.path.exists(out):
        os.remove(out)
    if keep is not None:
        with open(out, "w") as fh:
            fh.write(keep)
    with open(fasta, "w", encoding="utf-8", newline="") as fh:
        fh.write(f">{name}\n{seq}\n" if text is None else text)
    p = subprocess.run([sys.executable, script, fasta, out, *options], capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr, out


def written(name, seq, *options, text=None):
    """Run make_gfa.py on a file that it must accept. Returns (stdout, stderr, path of the graph)."""
    status, stdout, stderr, out = run(name, seq, *options, text=text)
    if status != 0 or not os.path.exists(out):
        fail(f"{name}: make_gfa.py stopped with status {status}: {stderr.strip()[:300]}")
    return stdout, stderr, out


def n_places(seq):
    """The runs of N of a FASTA sequence as the report must name them: {length: text}. A run that
    crosses the end of the sequence is one run in two parts."""
    runs = [(m.start() + 1, m.end()) for m in re.finditer("N+", seq)]
    if len(runs) > 1 and runs[0][0] == 1 and runs[-1][1] == len(seq):
        (_, hi), (lo, _) = runs.pop(0), runs.pop()
        return {**n_places_text(runs), len(seq) - lo + 1 + hi: f"bases {lo} to {len(seq)} and 1 to {hi}"}
    return n_places_text(runs)


def n_places_text(runs):
    return {hi - lo + 1: f"base {lo}" if lo == hi else f"bases {lo} to {hi}" for lo, hi in runs}


def check_report(name, seq, stdout, rows, words):
    """The report must name every run of N of the FASTA in the row of its segment (`rows`: length of
    the run -> segment) and must hold `words`."""
    places = n_places(seq.upper())
    row = {}  # first word of a line -> the line; the rows of the table come before the other lines
    for line in stdout.splitlines():
        if line.strip():
            row.setdefault(line.split()[0], line)
    for length, segment in rows.items():
        want = places[length] if length == 1 else f"{length} N at {places[length]}"
        if not re.search(re.escape(want) + r"(?!\d)", row.get(segment, "")):
            fail(f"{name}: the report must show {want} in the row of {segment}, but the row is: "
                 f"{row.get(segment, '(no such row)')!r}")
    for w in words:
        if w not in stdout:
            fail(f"{name}: the report lacks {w!r}")


def same_bytes(name, out, expected, what):
    with open(out, "rb") as fh:
        if fh.read() != expected:
            fail(f"{name}: the graph differs from {what}")


def strand_words(opposite):
    """What the report must say about the strand of the FASTA."""
    return ["reverse complement of the FASTA" if opposite else "on the strand of the FASTA",
            f"insert_revcomp: {'true' if opposite else 'false'} if the library CSV is written on the strand of "
            "this FASTA"]


def links_of(path):
    """{segment: [the segments it is linked to]} of a graph, and the number of links."""
    with open(path) as fh:
        links = [line.rstrip("\n").split("\t") for line in fh if line.startswith("L")]
    if any(f[2] != "+" or f[4] != "+" or f[5] != "0M" for f in links):
        fail(f"{path}: a link is not written as '+ +' with the overlap 0M")
    nxt = {}
    for f in links:
        nxt.setdefault(f[1], []).append(f[3])
    return nxt, len(links)


def spell(graph, nxt, barcode):
    """The sequence of the path that a barcode takes through the graph. The state of a bit is looked
    up by the number of the bit, whatever the order of the bits in the graph."""
    name, seq, seen = "UPSTREAM", graph["UPSTREAM"], set()
    while name in nxt:
        options = nxt[name]
        if len(options) > 1:
            numbers = {BIT.fullmatch(b).group(1) for b in options}
            if len(numbers) != 1 or len(options) != 2:
                fail(f"the segments after {name} are {options}, not the two segments of one bit")
            i = int(numbers.pop())
            seen.add(i)
            options = [f"BIT{i}{'ON' if barcode[i] == '1' else 'OFF'}"]
        name = options[0]
        seq += graph[name]
    if name != "SPACER3" or len(seen) != len(barcode):
        fail(f"the path of barcode {barcode} ends at {name} after {len(seen)} bits")
    return seq


def gives_ref(name, seq, *options, text=None, opposite=False):
    """The run must write ref.gfa, and the report must name the two runs of N and the strand."""
    stdout, stderr, out = written(name, seq, *options, text=text)
    same_bytes(name, out, ref, "ref.gfa")
    check_report(name, seq, stdout, {20: "UPSTREAM", 1: "VARIANT"},
                 strand_words(opposite) + ["molecule without the variant: 4,683 nt",
                                           "the graph runs from BIT0 to BIT29"])


# ---------------------------------------------------------------- part 1: the plasmid of ref.gfa
with open(os.path.join(repo, "examples", "example_plasmid.fasta")) as fh:
    example = fh.read()
example_seq = "".join(example.split("\n")[1:])
gives_ref("example", example_seq, text=example)

mixed = "".join(rng.choice("01") for _ in range(30))
if len(set(mixed)) < 2:
    fail("the random barcode of the check holds one state only")
for label, states in (("all_off", "0" * 30), ("all_on", "1" * 30), ("random_bits", mixed)):
    gives_ref(label, plasmid(states))
base = plasmid(mixed)
n = len(base)
wrapped = "﻿>lower case\r\n\r\n" + "".join(base[i:i + 60].lower() + "\r\n" for i in range(0, n, 60))
gives_ref("other_layout", base, text=wrapped)
gives_ref("opposite_strand", revcomp(base), opposite=True)
# a circular map that starts k bases after the cut: the molecule starts at base n - k + 1 of the FASTA.
# The five starts lie in SPACER3, in the run of N of UPSTREAM, in bit 5, in SPACER1 and in SPACER2.
upstream_n = segs["UPSTREAM"].index("N")
in_bit5 = len(segs["UPSTREAM"]) + 5 * 21 + 10
in_spacer1 = len(segs["UPSTREAM"]) + 15 * 21 + 4
for k in (n - 500, upstream_n + 7, in_bit5, in_spacer1, len(segs["UPSTREAM"]) + 31 * 21 + 600):
    circular = base[k:] + base[:k]
    gives_ref(f"circular_{k}", circular, "--start", str(n - k + 1))
    # the reverse complement of that map: the cut lies k bases before its end
    gives_ref(f"circular_opposite_{k}", revcomp(circular), "--start", str(k + 1), opposite=True)
bits_fasta = os.path.join(work, "bits.fasta")
with open(bits_fasta, "w") as fh:
    for name, seq in segs.items():
        if name.startswith("BIT"):
            fh.write(f">{name} one of the two sequences of a bit\n{seq[:10]}\n{seq[10:]}\n")
gives_ref("bits_from_fasta", base, "--bits", bits_fasta)

# ---------------------------------------------------------------- part 2: variant on the side of bit 0
turned = turned_plasmid(mixed)
stdout, stderr, out_turned = written("turned", turned)
graph = load_gfa_segments(out_turned)
for name, seq in segs.items():
    want = revcomp(seq) if name.startswith("BIT") or name == "SPACER1" else seq
    if graph.get(name) != want:
        fail(f"turned: {name} must be {'the reverse complement of ' if want != seq else ''}the segment of ref.gfa")
if len(graph) != len(segs):
    fail(f"turned: the graph has {len(graph)} segments, ref.gfa has {len(segs)}")
nxt, n_links = links_of(out_turned)
if n_links != 122 or sorted(nxt["UPSTREAM"]) != ["BIT29OFF", "BIT29ON"] or nxt["BIT0ON"] != ["SPACER2"]:
    fail("turned: the graph must have 122 links and run from UPSTREAM over BIT29 down to BIT0 and SPACER2")
for _ in range(200):
    barcode = "".join(rng.choice("01") for _ in range(30))
    if spell(graph, nxt, barcode) != revcomp(turned_plasmid(barcode)):
        fail(f"turned: the path of barcode {barcode} does not spell the reverse complement of the plasmid")
turned_words = ["the graph runs from BIT29 to BIT0", "hold the reverse complement of the sequences in the bit file",
                f"{mixed} in this plasmid, bit 0 first", "molecule without the variant: 4,683 nt"]
check_report("turned", turned, stdout, {20: "UPSTREAM", 1: "VARIANT"}, strand_words(True) + turned_words)
with open(out_turned, "rb") as fh:
    turned_graph = fh.read()
stdout, stderr, out = written("turned_opposite", revcomp(turned))
same_bytes("turned_opposite", out, turned_graph, "the graph of the other strand of the same plasmid")
check_report("turned_opposite", revcomp(turned), stdout, {20: "UPSTREAM", 1: "VARIANT"},
             strand_words(False) + turned_words)
k = 2000
stdout, stderr, out = written("turned_circular", turned[k:] + turned[:k], "--start", str(n - k + 1))
same_bytes("turned_circular", out, turned_graph, "the graph of the same plasmid without --start")
check_report("turned_circular", turned[k:] + turned[:k], stdout, {20: "UPSTREAM", 1: "VARIANT"}, strand_words(True))
# the graph itself as the bit file: its BIT segments hold the reverse complement, and the graph stays the same
stdout, stderr, out = written("turned_own_bits", turned, "--bits", out_turned)
same_bytes("turned_own_bits", out, turned_graph, "the graph made with the bits of ref.gfa")
if "the graph runs from BIT29 to BIT0" not in stdout or "hold the reverse complement" in stdout:
    fail("turned_own_bits: the report must show the order BIT29 to BIT0 and bit segments as in the bit file")

# ---------------------------------------------------------------- part 3: another design
def random_dna(length):
    return "".join(rng.choice("ACGT") for _ in range(length))


small = {f"BIT{i}{s}": random_dna(rng.randrange(12, 19)) for i in range(10) for s in ("OFF", "ON")}
gap1, gap2 = random_dna(17), random_dna(9)
far_side = random_dna(300)                                  # beyond the barcode, away from the variant
to_variant = random_dna(54) + "NNNNNN" + random_dna(60)     # between the barcode and the variant, with a run of N
beyond = random_dna(200)                                    # beyond the variant


def small_barcode(states):
    parts = []
    for i, s in enumerate(states):
        parts.append(small[f"BIT{i}{'ON' if s == '1' else 'OFF'}"])
        parts += [gap1] if i == 2 else [gap2] if i == 6 else []
    return "".join(parts)


def small_after(states):   # variant on the side of the last bit
    return far_side + small_barcode(states) + to_variant + "N" + beyond


def small_before(states):  # variant on the side of bit 0
    return revcomp(beyond) + "N" + revcomp(to_variant) + small_barcode(states) + revcomp(far_side)


small_bits = os.path.join(work, "small_bits.fasta")
with open(small_bits, "w") as fh:
    fh.write("".join(f">{name}\n{seq}\n" for name, seq in small.items()))
for label, molecule, on_graph in (("small_after", small_after, lambda s: s), ("small_before", small_before, revcomp)):
    stdout, stderr, out = written(label, molecule("0110100101"), "--bits", small_bits)
    graph = load_gfa_segments(out)
    if not {"SPACER1", "SPACER1_2", "SPACER2", "SPACER3", "UPSTREAM", "VARIANT"} <= set(graph) or len(graph) != 26:
        fail(f"{label}: unexpected segments {sorted(graph)}")
    nxt, n_links = links_of(out)
    if n_links != 42:  # 2 + 4 + 4 + 2 + 2 + 4 + 4 + 4 + 2 + 2 + 4 + 4 + 2 + 1 + 1
        fail(f"{label}: the graph has {n_links} links, not 42")
    first = set(graph) - {b for bs in nxt.values() for b in bs}
    if first != {"UPSTREAM"}:
        fail(f"{label}: the segments without a link to them are {sorted(first)}, not UPSTREAM alone")
    spelled = {}  # barcode of a path, read by bit number -> its sequence
    stack = [("UPSTREAM", {}, graph["UPSTREAM"])]
    while stack:
        name, state, seq = stack.pop()
        if name not in nxt:
            barcode = "".join(state.get(i, "?") for i in range(10))
            if name != "SPACER3" or barcode in spelled:
                fail(f"{label}: a path ends at {name}, or two paths have the barcode {barcode}")
            spelled[barcode] = seq
        for b in nxt.get(name, []):
            m = BIT.fullmatch(b)
            if m and int(m.group(1)) in state:
                fail(f"{label}: a path holds bit {m.group(1)} twice")
            stack.append((b, {**state, int(m.group(1)): "1" if m.group(2) == "ON" else "0"} if m else state,
                          seq + graph[b]))
    wanted = {"".join(states): on_graph(molecule("".join(states))) for states in itertools.product("01", repeat=10)}
    if spelled != wanted:
        fail(f"{label}: the {len(spelled)} paths of the graph do not spell the molecules of the 1,024 barcodes")
    p = subprocess.run([sys.executable, os.path.join(repo, "scripts", "fix_gfa.py"), out, out + ".clean"],
                       capture_output=True, text=True)
    if p.returncode != 0 or p.stderr.strip() or "26 segments, 42 links, 10 bits" not in p.stdout:
        fail(f"{label}: fix_gfa.py does not accept the graph: {(p.stderr or p.stdout).strip()[:300]}")
    check_report(label, molecule("0110100101"), stdout, {6: "SPACER2", 1: "VARIANT"},
                 ["0110100101 in this plasmid, bit 0 first",
                  f"molecule without the variant: {len(molecule('0110100101')) - 1:,} nt",
                  "the graph runs from BIT0 to BIT9" if label == "small_after" else "the graph runs from BIT9 to BIT0"]
                 + strand_words(label == "small_before"))
    if stderr.strip():
        fail(f"{label}: unexpected warning: {stderr.strip()[:300]}")

# ---------------------------------------------------------------- part 4: files that must be refused
off = "0" * 30
s1, s3 = segs["SPACER1"], segs["SPACER3"]
one_base = segs["BIT7OFF"][:9] + ("A" if segs["BIT7OFF"][9] != "A" else "C") + segs["BIT7OFF"][10:]
short_bits = os.path.join(work, "bits_without_bit4on.fasta")
with open(short_bits, "w") as fh:
    fh.write("".join(f">{name}\n{seq}\n" for name, seq in segs.items()
                     if name.startswith("BIT") and name != "BIT4ON"))
refusals = [
    # name, sequence (None: a whole file from `whole_files`), options, words that the message must hold
    ("variant_as_bases", plasmid(off, variant="ACGTACGTAC"), [],
     ["no single N in the plasmid", "The plasmid has 20 N at bases 1022 to 1041"]),
    ("variant_as_run", plasmid(off, variant="NNNNN"), [], ["no single N in the plasmid", "5 N at bases 3017 to 3021"]),
    ("no_n_at_all", plasmid(off, variant="ACGT").replace("N", "A"), [], ["no single N in the plasmid"]),
    ("two_single_n", plasmid(off, SPACER3=s3[:200] + "N" + s3[201:]), [],
     ["2 single N in the plasmid (1 N at base 3017, 1 N at base 3218)"]),
    ("variant_between_bits", plasmid(off, variant="", SPACER1=s1[:10] + "N" + s1[11:]), [],
     ["the single N of the variant lies between the bits (base 1388)"]),
    ("run_between_bits", plasmid(off, SPACER1=s1[:10] + "NN" + s1[12:]), [],
     ["N between the bits (2 N at bases 1388 to 1389)"]),
    ("other_letter", "R" + plasmid(off)[1:], [], ["characters other than A, C, G, T and N: R", "at base 1)"]),
    ("bit_with_a_typo", plasmid(off, BIT7OFF=one_base), [],
     ["lacks 1 of the 30 bits", "BIT7", "BIT6 lies at bases 1189 to 1209",
      "BIT7OFF with 1 difference, at bases 1210 to 1230"]),
    ("bit_twice", plasmid(off, SPACER3=s3[:100] + segs["BIT3OFF"] + s3[100:]), [], ["BIT3 occurs 2 times"]),
    ("both_states", plasmid(off, SPACER3=s3[:100] + segs["BIT3ON"] + s3[100:]), [], ["BIT3 occurs 2 times"]),
    ("two_sequences", None, [], ["holds 2 sequences"]),
    ("no_header", None, [], ["is not a FASTA file"]),
    ("empty_file", None, [], ["holds 0 sequences"]),
    ("starts_in_spacer1", base[in_spacer1:] + base[:in_spacer1], [],
     ["do not follow each other in the order of their numbers: BIT0", "follows BIT29", "--start"]),
    ("starts_in_bit5", base[in_bit5:] + base[:in_bit5], [], ["lies across the end of the molecule", "--start"]),
    ("bit_on_other_strand", plasmid(off, BIT8OFF=revcomp(segs["BIT8OFF"])), [],
     ["both strands", "1 on the opposite strand (BIT8OFF at bases 1231 to 1251)"]),
    ("two_bits_swapped", plasmid(off, BIT3OFF=segs["BIT4OFF"], BIT4OFF=segs["BIT3OFF"]), [],
     ["do not follow each other in the order of their numbers"]),
    ("last_bit_absent", plasmid(off, BIT29OFF=""), [],
     ["BIT29", "BIT28 lies at bases 1672 to 1692", "only the bits 0 to 28", "--bits"]),
    ("no_spacer2", plasmid(off, SPACER2=""), [], ["next to the barcode", "SPACER2"]),
    ("no_upstream", plasmid(off, UPSTREAM=""), [], ["away from the variant", "UPSTREAM"]),
    ("no_spacer3", plasmid(off, SPACER3=""), [], ["ends with the variant", "SPACER3"]),
    ("start_0", plasmid(off), ["--start", "0"], ["--start must be"]),
    ("start_too_high", plasmid(off), ["--start", str(n + 1)], ["--start must be"]),
    ("bits_lack_a_state", plasmid(off), ["--bits", short_bits], ["lacks BIT4ON"]),
    ("no_bits_in_file", plasmid(off), ["--bits", os.path.join(repo, "examples", "example_plasmid.fasta")],
     ["holds no sequence with the name BIT<i>ON or BIT<i>OFF"]),
    ("other_plasmid", random_dna(3000) + "N" + random_dna(500), [], ["none of the 60 bit sequences"]),
]
whole_files = {"two_sequences": f">first\n{plasmid(off)}\n>second\n{plasmid(off)}\n",
               "no_header": plasmid(off) + "\n", "empty_file": ""}
for name, seq, options, words in refusals:
    status, stdout, stderr, out = run(name, seq, *options, text=whole_files.get(name),
                                      keep="graph of an earlier run\n")
    if status != 1:
        fail(f"{name}: make_gfa.py must stop with exit status 1, but the status is {status}")
    for w in words:
        if w not in stderr:
            fail(f"{name}: the message must hold {w!r}, but it is: {stderr.strip()[:400]!r}")
    if "Traceback" in stderr:
        fail(f"{name}: make_gfa.py stopped with a traceback")
    with open(out) as fh:
        if fh.read() != "graph of an earlier run\n":
            fail(f"{name}: make_gfa.py changed the graph file although it refused the FASTA")
# the graph must not be written over the FASTA file
fasta = os.path.join(work, "same_file.fasta")
with open(fasta, "w") as fh:
    fh.write(f">same_file\n{plasmid(off)}\n")
p = subprocess.run([sys.executable, script, fasta, fasta], capture_output=True, text=True)
with open(fasta) as fh:
    if p.returncode != 1 or "is the FASTA file itself" not in p.stderr or not fh.read().startswith(">same_file"):
        fail("same_file: make_gfa.py must refuse to write the graph over the FASTA file")
n_cases += 1

# ---------------------------------------------------------------- part 5: warnings
stdout, stderr, out = written("short_spacer3", plasmid(off, SPACER3=s3[:25]))
if "WARNING: SPACER3 is 25 nt long" not in stderr or load_gfa_segments(out)["SPACER3"] != s3[:25]:
    fail(f"short_spacer3: the graph must be written with a warning about SPACER3: {stderr.strip()[:300]!r}")
near = s3[:10] + "NNN" + s3[13:]
stdout, stderr, out = written("n_next_to_variant", plasmid(off, SPACER3=near))
if "WARNING: N within 40 bases of the variant (3 N at bases 3028 to 3030)" not in stderr \
        or load_gfa_segments(out)["SPACER3"] != near:
    fail(f"n_next_to_variant: the graph must be written with a warning about the N: {stderr.strip()[:300]!r}")
far = s3[:200] + "NNNN" + s3[204:]
stdout, stderr, out = written("n_far_from_variant", plasmid(off, SPACER3=far))
if stderr.strip() or load_gfa_segments(out)["SPACER3"] != far:
    fail(f"n_far_from_variant: the run of N must stay in SPACER3 without a warning: {stderr.strip()[:300]!r}")
check_report("n_far_from_variant", plasmid(off, SPACER3=far), stdout, {20: "UPSTREAM", 4: "SPACER3", 1: "VARIANT"}, [])
stdout, stderr, out = written("no_warning", plasmid(off))
if stderr.strip():
    fail(f"no_warning: the plasmid of ref.gfa must give no warning: {stderr.strip()[:300]!r}")

print(f"{n_cases} runs of make_gfa.py: the graphs, the reports and the refusals are as expected")
print("MAKE_GFA PASSED")
