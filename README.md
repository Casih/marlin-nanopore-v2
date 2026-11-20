# marlin-nanopore v2

Nanopore reads of a barcoded plasmid pool go in. For every barcode the pipeline reports which
variant of a designed DNA library the barcode carries, how many reads support that call, and
how clean the support is.

Every plasmid of the pool carries one variant and one barcode. The pipeline reads both from
each read, pools the reads that share a barcode, and picks the variant of the library that
fits them best. A variant is a DNA sequence and nothing more: the pipeline compares it with
the reads and never interprets it.

| word | meaning |
|---|---|
| variant | one member of the designed library: a DNA sequence |
| library | the CSV file that lists all variants |
| insert | the bases cut out of one read between the two flanks of the variant position |
| barcode | the string of bits read from one molecule (`1` = ON) |
| call | the variant assigned to a barcode |

This is v2 of [marlin-nanopore](https://github.com/DanielScottEaton/marlin-nanopore). The
original code is kept in the history of this repository under the tag `v1.0`
(`git checkout v1.0`).

```
pod5 (per flow cell) -> dorado -> length filter -> GraphAligner (barcode)
-> insert extraction and library search per read -> barcode correction -> pooled scoring
-> barcode_variant_map.tsv + QC
```

To see what a finished run looks like, download `examples/example_viewer.html` and open it in a
browser. It is the [viewer](#viewer) of a simulated run: the reads are simulated, and the
library is random DNA.

Contents

* [What is new in v2](#what-is-new-in-v2)
* [1. Install](#1-install-once)
* [2. Configure](#2-configure)
* [3. Test](#3-test)
* [4. Run](#4-run)
* [Outputs](#outputs-out_dirfinal)
* [Viewer](#viewer)
* [QC notebook and diagnostics](#qc-notebook-and-diagnostics)
* [Things to check on the first real run](#things-to-check-on-the-first-real-run)
* [Design decisions](#design-decisions)
* [Known limitations](#known-limitations)
* [License](#license)

---------------------------------------------------------------------------------------------

## What is new in v2

v1 answered "what is the consensus sequence behind each barcode" and left the question "which
variant of the library is that" to a notebook. v2 answers the second question directly, uses
every read of a barcode as evidence, and attaches quality measures to each call. The v1 column
describes the code at the tag `v1.0`.

| | v1 | v2 |
|---|---|---|
| Raw data | fast5 files of one folder (`fast5_path`) | pod5 files of any number of flow cells (`runs:` in `config.yaml`); FASTQ files of an earlier basecalling can be used with `fastq_dir` |
| Basecalling | `guppy_basecaller`, configured with `--flowcell` and `--kit` | `dorado basecaller` with the model given as a path (`dorado.model`) |
| Workflow engine | Snakemake 5.26.1, `cluster:` string in the profile | Snakemake 9 or newer with the `cluster-generic` executor plugin |
| Job graph | three checkpoints, so the graph is rebuilt while the workflow runs | no checkpoint: the chunks are listed when the workflow is parsed, so `snakemake -n` shows every job |
| Failed jobs | the profile has no command that asks Slurm for the state of a job | `profiles/slurm/status.py` asks `sacct`, so a job that Slurm kills (time limit, memory) counts as failed and is tried once more |
| Reference graph | one graph in the repository and no script that writes one; copied to the output folder unchanged | `make_gfa.py` writes the graph from a FASTA file of the plasmid; `fix_gfa.py` writes a normalised copy (line endings, separators, upper case) and stops if `UPSTREAM`, a bit, `SPACER2` or `SPACER3` is missing |
| GraphAligner | `-x dbg -b 20 -C 1000`, one CPU per job | `-x vg --precise-clipping 0.75`, four threads; a read whose best alignment is under 70 % identity gets the status `low_identity` |
| Barcode call | from the last alignment line of a read, if its path holds the first and the last segment of the graph; the bits are read in path order and are not counted | from the best alignment of a read (most bit segments, then most matching bases); every bit of the graph must appear exactly once |
| Reads that fail | not recorded | every read that passes the length filter gets a row with a `status` (`ok`, `no_insert`, `no_alignment`, `low_identity`, `incomplete_barcode`, `mixed_orientation`); reads outside the length window are counted |
| Barcode errors | not corrected; a barcode with fewer reads than `depth_threshold` is discarded | barcodes one bit apart are merged into the more abundant one when the read counts and the variant calls allow it; barcodes with few reads are kept and labelled `low_depth` |
| Variant identity | medaka consensus per barcode, aligned with minimap2 to a reference built from the graph path of one of its reads, reported as a CIGAR string; the notebook then cuts the variant out of the aligned consensus at fixed positions and looks it up in the library table by exact match | the insert between `SPACER2` and `SPACER3` is cut out of every read and compared with the library by edit distance; all reads of a barcode are scored together |
| Confidence | no quality column in `output.tsv` | `score`, `margin` to the second best variant, `purity`, the alternative variant, and flags for collisions, ties and inserts that match no variant well |
| Main output | `output.tsv` (`barcodeid`, `barcode`, `consensus`, `reference`, `alignmentstart`, `cigar`, `subsample`) | `barcode_variant_map.tsv` (barcode, call, read support, quality columns), `variant_summary.tsv`, `qc_summary.tsv`, `qc_plots.png` |
| Dependencies | `environment.yml` lists 19 packages, among them GraphAligner, medaka, minimap2, samtools, vg, dask and biopython; the Snakefile also calls `guppy_basecaller` | `envs/pipeline.yaml` lists 9: Python, Snakemake and its executor plugin, GraphAligner, edlib, pandas, numpy, matplotlib and pyyaml; dorado is installed separately |
| QC notebook | starts a dask cluster of 40 Slurm workers to compute the nearest Hamming distance of every barcode and to process the consensus table | needs no cluster; adds checks for restriction sites at the segment junctions of the graph and in the library |

### File by file

No v2 script reuses a v1 file name, because the steps themselves changed. This is how the files
at the tag `v1.0` map onto the new ones.

| v1 | v2 | change |
|---|---|---|
| `lDE26_Sequencing.smk`, `lDE26_Sequencing_Test.smk` | `Snakefile` | one file; the two v1 files differ only in the config they load |
| `configs/lDE26_Sequencing_config.yaml`, `configs/lDE26_Sequencing_testconfig.yaml` | `config.yaml`, `test/config.test.yaml` | new keys, see [Configure](#2-configure) |
| `environment.yml` | `envs/pipeline.yaml` | smaller environment |
| `profiles/slurm/config.yaml` | `profiles/slurm/config.yaml`, `profiles/slurm/status.py` | syntax of the executor plugin; job status script added |
| `reference_sequences/lDE26.gfa` | `ref.gfa` | example graph with the variant between `SPACER2` and `SPACER3`; the v1 graph ends at `SPACER2` |
| `command.txt` | [Run](#4-run) in this file | the commands that start a run |
| `scripts/group_fast5.py` | chunk discovery inside `Snakefile` | pod5 files are grouped when the workflow is parsed |
| `scripts/regroup_reads.py` | `scripts/filter_reads.py` | length filter per chunk; also records a histogram of read lengths |
| `scripts/get_barcodes.py` | `scripts/parse_reads.py` | barcode call, plus insert extraction and library search |
| `scripts/set_barcode_threshold.py` | `scripts/correct_barcodes.py` | error correction replaces the depth threshold |
| `scripts/group_barcodes.py`, `scripts/aggregate_cigars.py`, `scripts/gather_data.py`, `scripts/merge_outputs.py`, and the medaka and minimap2 rule of the Snakefile | `scripts/score_shard.py`, `scripts/report.py` | scoring all reads of a barcode against the library replaces consensus building |
| `Barcode_QC_and_Export.ipynb`, `QC_outputs/closest_match.npy` | `notebook/nanopore_QC_v2.ipynb` | rewritten; the files the notebook writes are not committed |
| none | `scripts/common.py`, `scripts/fix_gfa.py` | shared helpers; graph check |
| none | `scripts/make_gfa.py`, `examples/example_plasmid.fasta` | writes the reference graph of a plasmid from a FASTA file; the example plasmid in that format |
| none | `scripts/bit_usage.py`, `scripts/diagnose_inserts.py`, `scripts/diagnose_collisions.py`, `scripts/neighbour_leakage.py`, `scripts/neighbour_pairs.py` | diagnostics run by hand |
| none | `test/`, `examples/example_library_design.csv` | simulated reads with a truth table, and an example library of random DNA to run them on |
| none | `viewer/`, `examples/example_viewer.html` | HTML viewer for a finished run, in one file; the viewer of the simulated run of the test |

To see the change as a git diff: `git diff v1.0 HEAD --stat`.

---------------------------------------------------------------------------------------------

## 1. Install (once)

A run from pod5 files is set up for a Slurm cluster with a GPU partition. It also needs conda
or mamba, and this repository. The test in step 3 needs only the conda environment.

```bash
git clone <URL of this repository>
cd marlin-nanopore-v2
```

Versions below were current on 2026-11-19. Check the links before installing.

### dorado (GPU basecaller)

Latest release: <https://github.com/nanoporetech/dorado/releases>

```bash
mkdir -p ~/software && cd ~/software
VER=2.1.2                       # replace with the latest version shown on the releases page
wget https://cdn.oxfordnanoportal.com/software/analysis/dorado-${VER}-linux-x64.tar.gz
tar -xzf dorado-${VER}-linux-x64.tar.gz
~/software/dorado-${VER}-linux-x64/bin/dorado --version

# Download the model once (compute nodes may have no internet).
# Newest DNA SUP model for R10.4.1 is sup@v5.2.0 (5 kHz data). List all with: dorado download --list
~/software/dorado-${VER}-linux-x64/bin/dorado download \
    --model dna_r10.4.1_e8.2_400bps_sup@v5.2.0 \
    --models-directory ~/software/dorado_models
```

Check on a GPU node that the NVIDIA driver is new enough. dorado's README asks for driver
525.105 or newer on Linux, and the release notes of dorado 2.0.0 raise the minimum supported
CUDA version to 12.8. Replace `gpu_quad` with the GPU partition of your cluster:

```bash
srun -p gpu_quad --gres=gpu:1 -t 10 --pty nvidia-smi
```

### Everything else (conda / mamba)

```bash
# if you have no conda: module load miniconda3   (or install Miniforge in your home dir)
cd /path/to/marlin-nanopore-v2
mamba env create -f envs/pipeline.yaml        # or: conda env create -f envs/pipeline.yaml
conda activate nanopore
snakemake --version && GraphAligner --version
```

This installs Python 3.11, Snakemake 9 or newer with the `cluster-generic` executor plugin,
GraphAligner, edlib, pandas, numpy, matplotlib and pyyaml.

The QC notebook additionally needs `jupyterlab`: `mamba install -n nanopore jupyterlab`.

---------------------------------------------------------------------------------------------

## 2. Configure

### Inputs you provide

**pod5 files**, one folder per flow cell (searched recursively). FASTQ files of an earlier
basecalling work too.

**Reference graph** (`ref.gfa`): the linearised plasmid as a GFA graph. It starts and ends where
the plasmid is cut before sequencing. Every bit is a pair of segments, ON and OFF, and a read
takes one of the two. The example graph has 30 bits and this order of segments:

```
UPSTREAM  BIT0 ... BIT14  SPACER1  BIT15 ... BIT29  SPACER2  VARIANT  SPACER3
```

| segment | what it is |
|---|---|
| `UPSTREAM` | plasmid backbone before the barcode (upstream of bit 0 in the example graph) |
| `BIT<i>ON`, `BIT<i>OFF` | the two states of bit `i`; bits are numbered from 0 without a gap |
| `SPACER1` | constant sequence between two bits (after bit 14 in the example graph) |
| `SPACER2` | sequence between the barcode and the variant |
| `VARIANT` | placeholder (`N`) at the position of the library variant |
| `SPACER3` | sequence after the variant |

A sequence may hold `N` where the base differs between molecules: GraphAligner aligns any base
to an `N`. `UPSTREAM` of the example graph has a run of 20 `N`, and the pipeline does not report
the bases that a read has there. Keep `N` out of the last `flank_len` bases of `SPACER2` and out
of the first `flank_len` bases of `SPACER3`: the pipeline searches these two flanks in the read
letter by letter, and an `N` counts as an error there.

`fix_gfa.py` checks at the start of a run that `UPSTREAM`, both segments of every bit,
`SPACER2` and `SPACER3` are present and that every bit segment has a link (`L` line) to it and a
link from it. It prints a warning when the ON and the OFF segment of a bit do not have the same
links, because a read that needs a missing link is called with a wrong bit. In a Slurm run the
warning is in `logs_slurm/`. The pipeline does not read the `VARIANT` placeholder by name: it
finds the insert between the last `flank_len` bases of `SPACER2` and the first `flank_len` bases
of `SPACER3`.

**Graph of your own plasmid.** `scripts/make_gfa.py` writes the graph from a FASTA file of the
plasmid:

```bash
python scripts/make_gfa.py my_plasmid.fasta my_ref.gfa
```

The FASTA file holds one sequence: one plasmid of your library as it is sequenced, from the
first base after the cut to the last base before it. Write it like this:

* **Bits:** every bit in the state that this plasmid has, as its ON or as its OFF sequence. Any
  barcode will do. The script finds a bit as an exact copy of one of its two sequences and
  writes both sequences to the graph.
* **Variant:** exactly one single `N` at the place of the library variant. The variant may lie
  on either side of the barcode, but not between two bits.
* **Bases that differ between the plasmids** and that the pipeline does not read, such as a
  UMI: two or more `N` in a row, as many as there are such bases. They may lie on either side
  of the barcode too, and they stay in the segment in which they lie.
* No other `N`, and no letter other than A, C, G, T and N.

Lower case, lines of any length and CRLF line endings are accepted, and either strand may be
given.

| option | use |
|---|---|
| `--bits FILE` | The two sequences of every bit: a graph with the segments `BIT<i>ON` and `BIT<i>OFF`, or a FASTA file with sequences of these names. Without this option the script takes the 30 bits of `ref.gfa`. Every bit of the file must be in the plasmid, so a plasmid with fewer bits needs a file with its bits only. |
| `--start POS` | For a FASTA that is a circular map and does not start where the plasmid is cut: the number of the first base after the cut, counted from 1 in the FASTA as written. The cut also decides on which side of the barcode the variant lies in the molecule, and with it the direction of the graph. |

The pipeline expects the barcode before the variant, so the script writes the graph in that
direction, whatever the strand of the FASTA:

* **Variant on the side of the last bit.** The bits run from bit 0 upwards, as in `ref.gfa`.
* **Variant on the side of bit 0.** The graph is written on the other strand. The bits run
  from the last bit down to bit 0, and the `BIT` segments hold the reverse complement of the
  sequences in the bit file. `UPSTREAM` is then the backbone beyond the last bit, and
  `SPACER2` holds the bases between bit 0 and the variant.

The pipeline reads the state of a bit from the name of its segment, so it reports every barcode
with bit 0 first for both kinds of graph. Bases between two bits become `SPACER1`, and a second
such place gets the name `SPACER1_2`.

The script prints where every segment lies in the FASTA, so that you can compare the graph with
your map. It also prints the order of the bits in the graph, the barcode of the plasmid, the
length of the molecule without the variant (for `min_readlength` and `max_readlength`), the
bases next to the variant, and which value of `insert_revcomp` belongs to a library that is
written on the strand of the FASTA.

The script stops with a message and writes nothing when a bit is missing or occurs twice, when
the bits do not follow each other in the order of their numbers, when the plasmid has no single
`N` or more than one, and when an `N` lies between two bits. The message gives the base numbers
of the FASTA. For a missing bit it also gives the closest match, which shows a typing error in
the map. The script prints a line that starts with `WARNING` and still writes the graph when
an `N` lies within 40 bases of the variant, and when `UPSTREAM`, `SPACER2` or `SPACER3` is
shorter than 40 nt, the default of `flank_len`.

`examples/example_plasmid.fasta` is the plasmid of `ref.gfa` in this format: it carries the
barcode `0101...01`, a run of 20 `N` before bit 0 and one `N` at the variant. The command
above, run on this file, gives `ref.gfa` again.

To change a graph by hand instead, keep the segment names and write every sequence on one line
and without blanks. For another number of bits, remove or add the two `S` lines of a bit
together with its `L` lines. Two bits next to each other need four links, one for each pair of
states.

**Library CSV**: one row per variant.

| column | required | content |
|---|---|---|
| `sequence` | yes | DNA of the variant: the bases between the two flanks. White space around it is removed and letters are upper cased. |
| `variant_id` | no | ID of the variant, any text. Without this column the row number (counted from 0) is the ID. |
| any other | no | ignored by the pipeline; the notebook carries every column into its table, and the viewer shows and searches every column |

An ID is text and stays exactly as written: `007` does not become `7`, and `NA` is an ID like
any other. In every output a variant is also addressed by its row number in this file,
`variant_idx`, counted from 0. The sequences may be written on either strand, see
[Orientation of the library](#orientation-of-the-library).

`examples/example_library_design.csv` shows the format. It holds 400 variants of random DNA,
30 to 240 nt long, with the columns `variant_id` and `sequence`. 40 of the variants are copies
of others with 1 to 3 substitutions, so that the test covers variants that are hard to tell
apart. `test/make_example_library.py` writes the file.

### `config.yaml`

Edit every `/path/to/...` entry, then check the settings in the list below and the partition
names (see [Slurm settings](#slurm-settings)). The other values can stay for a first run.
Comments in the file explain the settings. Write each path in full, relative to the repository
folder, or with a leading `~` for your home folder.

* `out_dir`, `gfa`, `library`: the output folder and the two inputs above.
* `runs:` one entry per flow cell, each with its `pod5_dir`. The name of the entry is the run
  name in the outputs. Write it without blanks. A name that YAML does not read as text, such as
  a number or a date, needs quotes (`"20261119":`). To use existing basecalls give `fastq_dir`
  instead: every `*.fastq`, `*.fastq.gz`, `*.fq` and `*.fq.gz` file below it becomes one chunk.
  `out_dir` must lie outside every `fastq_dir`, because the pipeline writes FASTQ files below
  `out_dir`. On a cluster every job lists the files again and numbers them in sorted order, so
  do not add or remove files in these folders while the pipeline runs.
* `dorado.bin` and `dorado.model`: the dorado program and the model folder of step 1. The
  `dorado` block and `pod5_chunk_size` (pod5 files per basecalling job, 10 when the key is
  absent) are used only for runs that give `pod5_dir`.
* `min_readlength`, `max_readlength`: the length window of one intact linearised plasmid. The
  example graph is 4,683 nt without the variant, so with the example library a whole molecule
  is 4,713 to 4,923 nt long, and the default window is 4,400 to 5,000 nt.
* `insert_min`, `insert_max` (15 and 400 nt): the shortest and the longest insert that is
  accepted. They must cover the lengths of your variants, counted without `insert_prefix`,
  with a margin for read errors: a read whose insert is one base beyond a limit is discarded.
  Set `insert_min` a few bases below the shortest variant and `insert_max` a few percent above
  the longest.
* `insert_revcomp`, `insert_prefix`: see [Orientation of the library](#orientation-of-the-library).

Snakemake reads `config.yaml` from the folder it is started in. A config file with a `runs`
entry that is passed with `--configfile` replaces `config.yaml`: the two are not merged, so
that file must hold every setting the run uses. A file without `runs` is merged into
`config.yaml`. `test/run_test.sh` builds its configs with `runs`, which keeps the runs of
`config.yaml` out of the test. A single value can be changed for one call with `--config`, for
example `--config n_shards=40`. A true or false setting is written as `true` or `false` there
(`--config insert_revcomp=true`). Any other value, such as `yes` or `1`, stops the workflow
with a message.

### Slurm settings

`profiles/slurm/config.yaml` builds the `sbatch` call of every job from the `resources:` line
of its rule in the `Snakefile`: `partition`, `time_min` (minutes), `mem_mb`, `cpus` and
`optflags` (further `sbatch` options). The CPU rules ask for the partition `short`, which is
written in the `resources:` lines of the `Snakefile`. The basecalling rule takes its
partition, time limit and GPU request from the `dorado` block of `config.yaml` (`partition`,
`time_min`, `slurm_gpu`). Change both to the partition names of your cluster. The profile
submits at most 100 jobs at a time (`jobs`) and tries a failed job once more (`retries`).

The time and memory limits are fixed numbers in the `resources:` lines. With `fastq_dir` one
FASTQ file is one chunk whatever its size, so a file with many millions of reads can exceed the
limits of `filter_reads`, `graphalign` and `parse_reads`. Split such a file, or raise
`time_min` and `mem_mb` of these rules.

### Orientation of the library

The pipeline turns every read to the strand of `ref.gfa` and cuts out the insert: the bases
between the last `flank_len` bases of `SPACER2` and the first `flank_len` bases of `SPACER3`.
Two keys say how the sequences of the library CSV relate to that insert.

* `insert_revcomp` (default `false`). `false`: the library is written on the strand of the
  graph, and the insert is matched as it was cut out. `true`: the library is written on the
  opposite strand, and the insert is reverse complemented before it is matched.
* `insert_prefix` (default `""`, none). Bases that open every library sequence but lie inside a
  flank of the graph, so that the cut out insert lacks them. The pipeline puts them back in
  front of the insert, after the reverse complement if there is one. With
  `insert_revcomp: true` these bases are the reverse complement of the first bases of
  `SPACER3`. With `insert_revcomp: false` they are the last bases of `SPACER2`. Only the
  letters A, C, G and T are accepted. The workflow stops before the first job when a library
  sequence does not start with these bases, and `parse_reads.py` stops when the spacer of the
  graph does not hold them at that place.

The defaults fit a library that is written on the strand of the graph and whose sequences are
exactly the bases between `SPACER2` and `SPACER3`. The example library is of this kind.

To find out which setting your library needs, look at one chunk before the full run. Do this
after the test of [step 3](#3-test) has passed. The command of point 1 submits cluster jobs and
waits for them, so start it as [step 4](#4-run) describes: from the repository folder, inside
`tmux` or `screen`.

1. Fill in `config.yaml` and ask Snakemake for the reads table of one chunk. Write the path
   with `out_dir` exactly as it stands in `config.yaml`:

   ```bash
   snakemake --profile profiles/slurm /path/to/out/reads/run1/chunk_0.tsv.gz
   ```

   This checks the graph, then basecalls, filters, aligns and parses the first chunk of `run1`,
   and nothing else. With `--configfile` or `--config`, name the target file first, because
   these options take every word that follows them.

   Look at the read counts of the chunk before you go on. Below `out_dir`,
   `stats/filter_run1_0.tsv` counts the reads that are `too_short`, `too_long` and
   `length_pass`, and its `lenbin_` rows are a histogram of the read lengths in bins of 50 nt.
   `stats/parse_run1_0.tsv` counts the reads per status. If `length_pass` is a small part of
   the reads, compare the histogram with the length window. If `status_ok` is a small part of
   `length_pass`, the graph does not fit the plasmid, see point 3 under
   [Things to check](#things-to-check-on-the-first-real-run). Point 2 needs reads with the
   status `ok`.

2. Compare the inserts of that chunk with the library:

   ```bash
   python scripts/diagnose_inserts.py /path/to/out/reads/run1/chunk_0.tsv.gz /path/to/library.csv
   ```

   The script takes a sample of up to 1,000 reads with the status `ok`. It reports the median
   distance of the inserts to their closest variant, once for the insert as written in the
   reads table and once for its reverse complement, then the difference in length, then up to
   five inserts aligned to their closest variant. Each example shows the insert in the
   orientation that matches better.

3. Read the report.
   * `reverse complement matches better in` is close to 100 % of the reads: set
     `insert_revcomp` to the other value.
   * `insert length minus library length` has a negative median and quartiles close to it: the
     library sequences hold bases that lie inside a flank. If
     `where the insert starts inside the library variant` shows the same number of bases, they
     are the first bases of every library sequence. Give them as `insert_prefix`, as the `lib`
     lines of the examples show them. If that line shows 0, they are the last bases, which
     `insert_prefix` does not cover: see [Known limitations](#known-limitations).
   * `insert length minus library length` has a positive median and quartiles close to it: the
     plasmid has bases between a flank and the variant that the graph lacks, as many as the
     median says. The line `where the library variant starts inside the insert` shows on which
     side they are: with the same number as the median they are the first bases of the `read`
     lines, with 0 the last bases. The `read` lines are on the strand of the library. For a
     library on the strand of the graph, add first bases to the end of `SPACER2` and last bases
     to the start of `SPACER3` in `ref.gfa`. For a library on the opposite strand, add the
     reverse complement of last bases to the end of `SPACER2`, and the reverse complement of
     first bases to the start of `SPACER3`.
   * `good matches (<= 0.10)` is near 0 % in both orientations, and the two `INSIDE` medians
     are far above the error rate of the reads or are not printed: the inserts are not variants
     of this library. Check `library` in the config.
   * The insert as written matches with a distance near the error rate of the reads, and the
     difference in length has a median of 0: the settings are right.

4. Change the setting and start the run. After a change of `insert_revcomp` or `insert_prefix`
   Snakemake repeats `parse_reads` and the steps after it, and keeps the basecalls and the
   alignments. After a change of `ref.gfa` it repeats the alignments too.

The reads cannot settle `insert_revcomp` for a library that holds a sequence and its reverse
complement as two variants. With the wrong setting every barcode of such a pair is called as
the other variant of the pair, without a flag, and `diagnose_inserts.py` prints the same
report under both settings. Take the setting from the construct instead: `false` when the
library sequences read from `SPACER2` to `SPACER3` on the strand of the graph.

## 3. Test

```bash
conda activate nanopore
bash test/run_test.sh
```

The test needs neither a GPU nor dorado and takes a few minutes on four cores
(`CORES=8 bash test/run_test.sh` uses eight). It first checks `fix_gfa.py`: a copy of the graph
with CRLF line endings, blanks between the fields and sequences in lower case must give the
same normalised graph, and a graph without `UPSTREAM` must be refused. Then
`test/check_make_gfa.py` checks `scripts/make_gfa.py`. FASTA files of the example plasmid must
give `ref.gfa` back: `examples/example_plasmid.fasta`, the plasmid with other barcodes, in
another layout, on the opposite strand and as a circular map. The same segments with the
variant on the side of bit 0 must give a graph on the other strand, and the path of a barcode
through it must spell the plasmid with that barcode. A plasmid of another design must give
graphs whose paths spell the molecules of all its barcodes, with the variant on either side.
Files with a misplaced `N`, a missing bit or a repeated bit must be refused. The check ends
with the line `MAKE_GFA PASSED`. Then `test/check_rules.py` checks the merge rules of the barcode
correction, the tiers and the flags on barcodes and reads written by hand, and ends with the
line `RULES PASSED`. The simulated reads cannot show these rules at work: no two simulated
barcodes are one bit apart, and no simulated barcode ends without a call. Then the test makes
three passes. Each pass simulates reads of a plasmid, runs the whole pipeline on them from
FASTQ (every step except basecalling) and compares the final tables with the truth table of
the simulation. Passes 1 and 2 use the plasmid in `ref.gfa`.

1. **Library on the strand of the graph.** This pass uses
   `examples/example_library_design.csv` with the default orientation
   (`insert_revcomp: false`, `insert_prefix: ""`). The simulated pool has reads of both strands
   with random errors, reads with one wrong bit, barcodes that carry two variants, barcodes on
   variants that have a near duplicate in the library, junk reads, and variants that get no
   barcode. The pass also builds the viewer.
2. **Library on the opposite strand.** This pass writes a small library whose sequences are on
   the strand opposite to the graph and whose first bases lie inside the `SPACER3` flank. It
   runs with `insert_revcomp: true` and the matching `insert_prefix`.
3. **Variant on the side of bit 0.** This pass puts the segments of `ref.gfa` together the
   other way round: the single `N` of the variant, the bases up to bit 0 with a run of 12 `N`
   in them, the 30 bits, and the bases after the last bit. `scripts/make_gfa.py` writes the
   graph of this plasmid, which runs from bit 29 down to bit 0, and the pass runs the example
   library on it. The barcodes of the final tables must equal the simulated ones, which are
   written with bit 0 first.

Each pass prints its comparison with the truth, which ends with the line `TEST PASSED`. The
last line of the script is `All three passes passed.` followed by the output folders. A pass fails
with `TEST FAILED: <reason>` when

* no simulated barcode reaches the main tier
* fewer than 99.5 % of the main tier barcodes that carry a single variant are called correctly
* fewer than half of the main tier barcodes that carry two variants are flagged, or none of
  them has the flag `low_purity`, or none has the flag `possible_collision`
* more than 10 % of the main tier barcodes that carry a single variant are flagged
* fewer than 90 % of the simulated reads are scored under their own barcode in a row with a
  call
* more than 5 % of the reported barcodes were not simulated (reads with a wrong bit were not
  merged into their barcode)
* a barcode is reported in more than one row
* the median of `median_len_offset` is 1 nt or more away from 0 among the main tier barcodes
  with a variant of at most 50 nt (not tested with fewer than 20 such barcodes)
* the median of `median_norm_dist` is above 0.065 among the main tier barcodes that carry a
  single variant (the simulated reads have 1 to 8 % errors)
* a count of `variant_summary.tsv` is not the number of such barcodes in the map
* the read funnel of `qc_summary.tsv` and the map hold different numbers of reads with a full
  barcode
* a barcode is in the wrong tier for its number of scored reads and `min_reads`
* an ID or `variant_len` in the map is not that of the library row that its index column names

A failed pass stops the script with exit status 1.

Everything lands in `test_sim/`:

| path | content |
|---|---|
| `test_sim/graph_check/` | the graphs written by the check of `fix_gfa.py` |
| `test_sim/make_gfa/` | the FASTA files and graphs of `test/check_make_gfa.py` |
| `test_sim/rules/` | library, reads table and output of `test/check_rules.py` |
| `test_sim/fastq/`, `test_sim/truth.tsv` | simulated reads and truth table of pass 1 |
| `test_sim/config.yaml` | config of pass 1: a complete config for a run from FASTQ files, as `--configfile` needs it |
| `test_sim/out/` | pipeline output of pass 1, with the final tables in `test_sim/out/final/` |
| `test_sim/viewer.html` | viewer of pass 1, see [Viewer](#viewer) |
| `test_sim/opposite/` | config, library, reads, truth table and pipeline output of pass 2 |
| `test_sim/turned/` | plasmid FASTA, graph, config, reads, truth table and pipeline output of pass 3 |

The test builds the viewer but does not open it. Open `test_sim/viewer.html` in a browser to
check the page: the QC tab shows six `PASS` lines, and the Variants tab lists the 400 variants
of the example library. `examples/example_viewer.html` is a copy of this page. Pass 1 stops
when the copy was not built from the current `viewer/viewer_template.html`. After a change of
the template, copy `test_sim/viewer.html` over it.

Snakemake also keeps its own records in `.snakemake/`, and the Snakefile creates an empty
`logs_slurm/`. Git ignores both folders and `test_sim/`.

The settings of the passes are in `test/run_test.sh`, and the error model is described at the
top of `test/simulate_reads.py`. All passes use the algorithm settings of
`test/config.test.yaml`, which are the values of `config.yaml` with fewer threads and fewer
scoring jobs.

To see how well the variants of your own library can be told apart, simulate it:
`LIB=my_library.csv bash test/run_test.sh` runs pass 1 on your file. The pass simulates 1,500
barcodes. When the library has variants with another variant within 3 edits, the first 100
barcodes carry such variants, and the comparison reports them on a line of their own
(`of these hard`). The simulator looks for such variants in a library of up to 5,000 variants.
For a larger library, write the row numbers of such variants (counted from 0, one per line) to
`test/hard_variants.txt`. Pass 1 uses this file when it exists, and the other passes never
read it. A
library with rows that repeat a sequence can end with `TEST FAILED`: a barcode of such a row is
called as either of the rows and is flagged. So can a library with very many near duplicates,
when more than 10 % of its barcodes are flagged although their calls are right.
`GFA=my_ref.gfa` replaces the graph in passes 1 and 2 and in the check of `fix_gfa.py`. Pass 3
and the check of `make_gfa.py` always use `ref.gfa`. The simulator follows the links of the
graph from `UPSTREAM` to `SPACER2`, so the graph needs 30 bits, which may run from bit 0
upwards or from bit 29 down to bit 0. The test keeps the read length window of 4,400 to
5,000 nt, so the graph plus the variant must fit into it: with the example graph (4,683 nt) a
variant of more than 317 nt does not. Reads outside the window are discarded, and the pass
fails when fewer than 90 % of the simulated reads are scored. `SIM=folder` writes to another
folder than `test_sim/`.

## 4. Run

```bash
conda activate nanopore
snakemake -n --profile profiles/slurm          # dry run: lists every job, nothing is submitted
snakemake --profile profiles/slurm
```

In the dry run, check the job table: there is one `basecall` job per `pod5_chunk_size` pod5
files, one `filter_reads`, `graphalign` and `parse_reads` job per chunk, and `n_shards`
`score_shard` jobs.

Start the run inside `tmux` or `screen`, or in a small job with a long time limit: Snakemake has
to stay alive while it submits the cluster jobs. Start it from the repository folder:
`config.yaml` is read there, and the output of every Slurm job goes to `logs_slurm/` there.
dorado and GraphAligner write their logs to `logs/` below `out_dir`. Without a cluster,
`snakemake --cores 8 --resources gpu=1` runs the same jobs on the local machine, with one
basecalling job at a time.

Before the first job, Snakemake builds the search index of the library once. This takes about
0.2 GB of memory for every million bases in the library. A line that starts with `WARNING`
counts rows of the library that need attention, and [Known limitations](#known-limitations)
explains each case. A library file that cannot be used stops the workflow with a message, also
in a dry run.

What the jobs do, in order. The paths in the last column are below `out_dir`.

| rule | program | what it does | writes |
|---|---|---|---|
| `fix_gfa` | `fix_gfa.py` | checks the reference graph and writes a normalised copy | `ref.clean.gfa` |
| `basecall` | dorado | basecalls `pod5_chunk_size` pod5 files in one GPU job | `basecalls/<run>/chunk_N.fastq.gz` |
| `filter_reads` | `filter_reads.py` | keeps the reads inside the length window | `filtered/<run>/chunk_N.fastq.gz`, `stats/filter_<run>_N.tsv` |
| `graphalign` | GraphAligner | aligns the reads to the graph; the path through the ON and OFF segments is the barcode | `gaf/<run>/chunk_N.gaf` |
| `parse_reads` | `parse_reads.py` | calls the barcode, cuts out the insert and lists the closest variants, for every read | `reads/<run>/chunk_N.tsv.gz`, `stats/parse_<run>_N.tsv` |
| `correct_barcodes` | `correct_barcodes.py` | merges barcodes one bit apart and splits the reads into `n_shards` groups | `groups/` |
| `score_shard` | `score_shard.py` | picks one variant per barcode from all of its reads | `scored/shard_<i>.tsv` |
| `report` | `report.py` | writes the final tables and plots | `final/` |

---------------------------------------------------------------------------------------------

## Outputs (`out_dir/final/`)

**`barcode_variant_map.tsv`**: one row per corrected barcode, with these columns in this order.

| column | meaning |
|---|---|
| `barcode` | corrected barcode, bit 0 first, `1` = ON |
| `n_reads` | reads with this barcode after correction |
| `n_reads_scored` | of those, the reads in which the insert was found |
| `n_raw_barcodes` | number of observed barcodes behind this one; 1 when nothing was merged into it |
| `reads_per_run` | reads per flow cell, written as `run1:12;run2:9` |
| `variant_idx` | the call: row number of the variant in the library CSV, counted from 0 |
| `variant_id` | ID of the call |
| `variant_len` | length of the library sequence of the call (nt) |
| `score` | sum over the scored reads of the edit distance to the call divided by the insert length. The distance of one read is capped at 30 % of its insert length, or at 10 edits when the insert is shorter than 34 nt. Lower is better. |
| `runner_up_idx`, `runner_up_id` | the variant with the second best score |
| `margin` | score of the runner up minus score of the call; one read adds about 0.3 at most, and more when its insert is shorter than 34 nt. Empty when there is no runner up. |
| `purity` | fraction of the scored reads whose own best match is the call, among the candidates of the barcode (the closest variants of its reads). A read that fits another candidate equally well counts 0.5, and so does a read that fits no candidate. When the call is the only candidate, every read counts 1, also a read that fits it badly, so read purity together with `median_norm_dist`. |
| `alt_idx`, `alt_id` | the most common other variant among the reads that fit another variant better than the call |
| `alt_frac` | fraction of the scored reads that prefer that other variant |
| `median_norm_dist` | median over the reads of the edit distance to the call divided by the length of the call; close to the error rate of the reads for a good call |
| `median_len_offset` | median of insert length minus library length; close to 0 for a good call |
| `tier` | `main` (at least `min_reads` scored reads), `low_depth` (fewer), `no_variant` (no call) |
| `flags` | the flags below, separated by commas; empty when there is none |

The three index columns (`variant_idx`, `runner_up_idx`, `alt_idx`) and `variant_len` are
integers and are empty when there is no such variant. The three ID columns (`variant_id`,
`runner_up_id`, `alt_id`) are text exactly as in the library CSV. Read them and `barcode` as
text. Otherwise a barcode loses its leading zeros, the IDs lose theirs when every ID is a number
(`007` becomes 7), and an ID such as `NA` is read as a missing value. Read the index columns
and `variant_len` as `Int64`: with the default type pandas turns an integer column that has
empty fields into floats (`278.0`):

```python
import pandas as pd

calls = pd.read_csv("/path/to/out/final/barcode_variant_map.tsv", sep="\t",
                    dtype={"barcode": str, "variant_id": str, "runner_up_id": str, "alt_id": str,
                           "variant_idx": "Int64", "runner_up_idx": "Int64", "alt_idx": "Int64",
                           "variant_len": "Int64"},
                    keep_default_na=False, na_values=[""])
clean = calls[(calls["tier"] == "main") & calls["flags"].isna()]   # unflagged main tier barcodes
```

A barcode has no runner up when the library search of its reads found a single variant.
`runner_up_idx`, `runner_up_id` and `margin` are then empty. A filter on `margin` has to keep
these rows, because a comparison with an empty value is false:
`clean[clean["margin"].isna() | (clean["margin"] >= 0.3)]`.

| flag | set when |
|---|---|
| `low_purity` | 3 or more scored reads, and `purity` below `purity_flag` (0.8) |
| `possible_collision` | 3 or more scored reads, of which at least 2 and at least `collision_frac` (0.25) fit one other variant better than the call |
| `tie` | the runner up has the same score as the call |
| `merge_tie` | a merge in the cluster of this barcode joined two barcodes one bit apart that had the same number of reads, so either of the two could be the true one. When both were merged into a barcode with more reads, that barcode carries the flag although its own bit string is not in doubt. The flag says nothing about the variant call. |
| `possible_off_library` | `median_norm_dist` above `offlib_flag` (0.15): the reads match no variant well |
| `no_insert_found` | tier `no_variant`: no read of the barcode has an insert |
| `no_library_hit` | tier `no_variant`: no insert of the barcode shares an 11-mer with a variant, so there is no candidate to score. An 11-mer that occurs in more than 500 variants does not count, see [Known limitations](#known-limitations). |

Nothing is filtered on purity or flags. Tighten later by filtering this table.

**`variant_summary.tsv`**: one row per variant of the library, with `variant_idx`, `variant_id`
and its number of barcodes: `n_barcodes_main`, `n_barcodes_main_unflagged`,
`n_barcodes_low_depth`.

**`qc_summary.tsv`**: the read funnel per flow cell, the numbers of the barcode correction, the
barcodes by tier, the flags among main tier barcodes, the library coverage
(`variants_with_>=1_main_barcode`, `variants_with_>=1_unflagged_main_barcode`) and the
distribution of `median_len_offset`. The funnel counts `reads_basecalled`, `too_short`,
`too_long` and `length_pass`, then one line per read status, named `status_ok`,
`status_no_insert` and so on:

| status | meaning |
|---|---|
| `ok` | whole barcode and insert found |
| `no_insert` | whole barcode, but a flank was not found, or the insert is shorter than `insert_min` or longer than `insert_max` |
| `no_alignment` | GraphAligner reported nothing for the read |
| `low_identity` | identity of the best alignment below `min_identity` |
| `incomplete_barcode` | the alignment does not run from `UPSTREAM` to `SPACER2` with every bit exactly once |
| `mixed_orientation` | the path of the alignment runs in both directions |

**`qc_plots.png`**: read length, reads per barcode, purity, barcodes per variant.

Intermediate tables worth knowing, below `out_dir`:

* `reads/<run>/chunk_N.tsv.gz`: every read that passed the length filter, with the columns
  `read_id run chunk read_len status orient identity barcode flank2_ed flank3_ed insert_len
  insert top_hits`. `insert` is the insert as it is matched, after `insert_revcomp` and
  `insert_prefix`. `top_hits` lists the closest variants as `variant_idx:distance`. `orient` is
  the strand of the read relative to the graph (`+` or `-`), `identity` the identity of its
  best alignment, and `flank2_ed` and `flank3_ed` the edit distances of the `SPACER2` flank and
  of the `SPACER3` flank. In a `no_insert` row both are empty when the `SPACER2` flank was not
  found, and `flank3_ed` is empty when the `SPACER3` flank was not found. When both are there,
  the insert length is outside `insert_min` to `insert_max`.
* `groups/barcode_clusters.tsv.gz`: which observed barcode was merged into which
  (`barcode n_reads corrected_barcode quick_variant_idx`).
* `groups/correction_stats.tsv`: the numbers of the barcode correction, among them
  `merges_blocked_by_variant`.

---------------------------------------------------------------------------------------------

## Viewer

`viewer/build_viewer.py` turns a finished run into one HTML file that opens in a current
Chrome, Firefox, Edge or Safari, with no server and no internet connection:

```bash
python viewer/build_viewer.py --final /path/to/out/final --library /path/to/library.csv \
    --title "my run" -o my_run_viewer.html
# optional, after the notebook has run: --qc-dir notebook/QC_outputs   adds every PNG of that folder
```

* **QC tab**: pass or check lines for several of the points listed under
  [Things to check](#things-to-check-on-the-first-real-run), the read funnel per flow cell,
  barcodes by tier and flag, the numbers of the barcode correction, and histograms of bit
  usage, barcodes per variant, reads per barcode, purity and insert length offset.
* **Variants tab**: every variant of the library with its ID, sequence, length, number of
  barcodes, reads and median purity. The table counts all barcodes of a variant and,
  separately, the unflagged main tier ones, so a variant that was seen only with flagged or low
  depth barcodes is not mistaken for one that is absent. Search by ID, sequence or any other
  column of the library CSV. Filter for variants without an unflagged barcode, without any
  barcode, or with a single unflagged barcode. Paste a barcode to find its variant. Selecting
  a variant lists its barcodes with their read support and flags.

`--library` must be the CSV the run used, since rows are matched by row number. The script
compares the number of rows, the IDs and the sequence lengths with the run and stops when they
differ. The file contains the library and every main and low depth barcode, so share it only
with people who may see the library. `--qc-dir` adds every PNG of the folder, so give each run
its own `QC_DIR` in the notebook. The script prints the size of the file.

`examples/example_viewer.html` is such a file, ready to try: the viewer of pass 1 of the
[test](#3-test), with simulated reads and the example library. On GitHub, open the file and
use the download button, because GitHub shows an HTML file as text.

The page needs JavaScript. On a cluster, copy the file to your own computer and open it in a
browser. JupyterLab opens an HTML file with scripts blocked: the page then shows a notice and
no data until you click `Trust HTML` above it.

---------------------------------------------------------------------------------------------

## QC notebook and diagnostics

`notebook/nanopore_QC_v2.ipynb` takes `out_dir/final/`, the library CSV and the reference
graph. Set the paths in its first code cell:

```python
PIPELINE_OUT = "../test_sim/out"
LIBRARY_CSV  = "../examples/example_library_design.csv"
REF_GFA      = "../ref.gfa"
QC_DIR       = "./QC_outputs"
RUN_LABEL    = "example"
```

The paths are relative to the `notebook/` folder. As committed they point at the output of
`bash test/run_test.sh`, so the notebook runs right after the test, and its saved outputs show
that simulated run. In that run section 5 prints a `CHECK` for the collision rate, because the
simulation puts two variants on 20 of its barcodes.

The notebook has twelve sections: read funnel, bit usage, restriction sites at the segment
junctions of the graph, barcode separation (nearest Hamming distance), effective barcode space
and expected collisions, read depth per barcode, variant assignment quality, flags, causes of
the collisions, library coverage, the analysis table, and a summary. Each section says what to
look for. Sections 1 to 11 print one or more `PASS` or `CHECK` lines, and section 12 repeats
all of them. The restriction site checks use a panel of enzymes that is defined in section 3.
Put the enzymes used on your own pool there.

It writes the QC figures and two tables to the folder `QC_DIR`:

* `{RUN_LABEL}_barcode_variant_table.tsv`: the analysis table, one row per barcode with a
  call, joined to the library by `variant_idx`. Its columns are `barcodeid barcode variant_idx
  variant_id n_reads n_reads_scored n_raw_barcodes purity margin median_norm_dist
  median_len_offset tier flags`, followed by the other columns of the library CSV (`sequence`
  and any further ones). `barcodeid` numbers the rows from 0, with the unflagged main tier
  barcodes first.
* `{RUN_LABEL}_variants_not_seen.csv`: the rows of the library that no main or low depth
  barcode carries, with `variant_idx` and `variant_id` in front.

`KEEP` in section 11 selects the barcodes of the analysis table. `KEEP = "seen"`, the default,
keeps every main and low depth barcode that has a call, flagged or not, so every variant with
a barcode has a row in the table. `KEEP = "clean"` keeps unflagged main tier barcodes only.
The file of the variants that were not seen is the same under both settings. Each row of the
table carries `tier`, `flags`, `n_reads_scored`, `purity`, `margin`, `median_norm_dist` and
`median_len_offset` for filtering later. Purity cannot vouch for a barcode with one scored
read, where it can only be 1.0 or 0.5. For those use `n_reads_scored` and `median_norm_dist`.

The scripts below are run by hand when a QC number looks wrong. The first lines of each file
give its usage. Run them from the repository folder.

| script | question it answers |
|---|---|
| `scripts/bit_usage.py` | is any bit, or any ON/ON pair of adjacent bits, depleted? Two adjacent bits can form a restriction site across their junction. In the example graph `BIT21ON` followed by `BIT22ON` forms a ScaI site, so a pool that is linearised with ScaI loses the barcodes with that pair. |
| `scripts/diagnose_inserts.py` | do the inserts match the library, and in which orientation? |
| `scripts/diagnose_collisions.py` | what do barcodes flagged `possible_collision` have in common? |
| `scripts/neighbour_leakage.py`, `scripts/neighbour_pairs.py` | are reads leaking between barcodes one bit apart? |

---------------------------------------------------------------------------------------------

## Things to check on the first real run

1. **Orientation of the library**, before the full run: see
   [Orientation of the library](#orientation-of-the-library). In a finished run, a library on
   the wrong strand shows in the flags: `possible_off_library` on most barcodes that have a
   call, and `tie` with `low_purity` (a purity of 0.5) on many of them. With a small library,
   such as the example, many barcodes have no call at all (tier `no_variant`, flag
   `no_library_hit`).
2. **`median_len_offset` should centre on 0** (last block of `qc_summary.tsv`). A constant
   positive value means that the plasmid has bases between a flank and the variant that the
   graph lacks. A constant negative value means that the library sequences hold bases that lie
   inside a flank. Point 3 under [Orientation of the library](#orientation-of-the-library)
   shows which bases these are and what to change. Reads also lose more bases than they gain,
   so the offset falls slowly with the length of the variant, by about 1 nt per 100 nt in the
   simulated reads of the test. A setup error shifts short and long variants by the same number
   of nt, and section 7 of the notebook prints the offset of both.
3. **Read funnel.** A large `status_incomplete_barcode` or `status_no_insert` count means that
   the graph does not match the plasmid, or that the plasmid is not cut where the graph starts
   and ends. `status_no_insert` also rises when variants are shorter than `insert_min` or
   longer than `insert_max`.
4. **Read length histogram** (`qc_plots.png`, all basecalled reads). It shows what another
   length window would keep, before you change `min_readlength` or `max_readlength`.
5. **Purity histogram.** A barcode that two plasmids share lies between 0.5 and 1. A broad
   tail of low purity points to a systematic problem. A library whose variants differ from each
   other by one base is the exception, see [Known limitations](#known-limitations).
6. **Bit usage.** Every bit should be ON in about half of the barcodes. A depleted pair of
   adjacent bits points to a restriction site at their junction (`scripts/bit_usage.py`,
   section 3 of the notebook). A pair that never occurs points to a missing link in the graph,
   for which `fix_gfa.py` prints a warning.

## Design decisions

* SUP basecalling: barcodes are called from single reads, so read accuracy matters most.
* Barcodes: GraphAligner (`-x vg`), every bit of the graph exactly once, `UPSTREAM` to
  `SPACER2` covered, orientation from the path, best alignment per read, identity of at least
  0.70.
* Error correction: directional merge as in UMI-tools
  (`count(parent) >= 2 * count(child) - 1`). The barcodes that are merged form a cluster, and
  its most abundant barcode is the corrected barcode. A merge is blocked when the quick call
  of the child disagrees with the quick call of that most abundant barcode. The quick call of
  a barcode is the most common best match of its reads (`quick_variant_idx` in
  `groups/barcode_clusters.tsv.gz`). A merge is not blocked when one of the two has no quick
  call. The block is needed because real barcodes one bit apart are expected. Take `N` random
  30 bit barcodes in which every bit is ON half of the time. They form `N * (N - 1) / 2` pairs,
  and each pair is one bit apart with probability `30 / 2^30`. The expected number of such
  pairs is therefore about `N * N * 30 / 2^31`, which is about 140 for 100,000 barcodes and
  about 14,000 for one million.
* Two quick calls within `variant_merge_tolerance` (3) edits of each other count as agreeing.
  In a library whose variants all lie within that distance of each other the block therefore
  never applies. With the key at 0, two barcodes that both have a quick call are merged only
  when the two calls are the same. `require_variant_match: false` switches the block off.
* Variant: reads are grouped by barcode first, then scored together against the library. A
  barcode needs at least 3 scored reads (`min_reads`) for the `main` tier. Barcodes with 1 or
  2 are reported as `low_depth`.
* A purity below `purity_flag` (0.8) sets the `low_purity` flag and removes nothing.
* No consensus is built: the variant is chosen from the known library by adding up the
  evidence of all reads of a barcode.
* A variant is addressed by its row number. IDs are text and pass through unchanged.

## Known limitations

* The simulation in `test/` draws errors at random positions, with more deletions inside
  homopolymer runs. Systematic errors of real reads are not modelled. The quality of a real run
  has to be read from its own data: `median_norm_dist`, the purity histogram, or a comparison
  of two halves of the reads, which you run yourself.
* The `merge_tie` flag marks a cluster in which a merge joined two barcodes one bit apart
  that had the same number of reads, so either of the two could be the true one. With
  `merge_ratio: 2` such a merge happens only between two barcodes with one read each. When
  both were merged into a barcode with more reads, that barcode carries the flag although its
  own bit string is not in doubt. The flag says nothing about the variant call.
* The barcode of a read is the path of its alignment through the graph. A molecule that lacks
  a whole bit segment still aligns through one of the two segments of that bit, so its reads
  get the status `ok` and a state for that bit, and the state can differ between reads of the
  same molecule. Such barcodes are reported like any other, and no flag marks them.
* The call is the variant of the library that fits the reads best. The pipeline does not check
  that the plasmid carries exactly that sequence. A copy of a variant with a few changed bases,
  such as a synthesis error, is reported as that variant and gets no flag.
  `possible_off_library` is set only when the inserts differ from every variant by more than
  `offlib_flag` (15 % of the variant length, read errors included), and such an insert is not
  identified.
* Reads with a whole barcode but without an insert (status `no_insert`) count in `n_reads`
  only. `purity`, `low_purity` and `possible_collision` are computed from the scored reads. A
  barcode that a library plasmid shares with a plasmid without an insert therefore looks
  clean. Its only trace is `n_reads_scored` far below `n_reads`.
* `low_purity` and `possible_collision` see a second plasmid on a barcode through the reads
  that fit another variant better than the call. When the second plasmid carries a library
  variant, `low_purity` is set once more than 20 % of the scored reads come from it. When its
  insert is not in the library, its reads fit no candidate and count as half support, so the
  barcode stays unflagged until they are more than 40 % of the scored reads. When the call is
  the only candidate they count as full support, and only `possible_off_library` can flag the
  barcode, once they are more than half of the scored reads.
* The flag `possible_off_library` mostly misses a barcode whose inserts are much shorter than
  the called variant. The distance of a read is capped at 30 % of its insert length, and the
  flag needs a distance above 15 % of the length of the variant, which an insert shorter than
  about half of the variant rarely reaches. Such a call has a strongly negative
  `median_len_offset`, so filter on that column as well.
* An insert shorter than `insert_min` or longer than `insert_max` is discarded, and its read
  gets the status `no_insert`. The limits apply to the insert as it is cut out, before
  `insert_prefix` is put back. Candidates are found by shared 11-mers, so a variant shorter
  than 11 nt cannot be called with any setting.
* An 11-mer that occurs in more than 500 variants is not used to find candidates. A variant
  without a rarer 11-mer cannot be called. The parent sequence in a library that also holds
  more than about 530 single base substitutions of it is such a case. Its barcodes do not
  stand out in the output: a read with an error shares an 11-mer with one of the
  substitutions, so most barcodes of the parent are called as one of the substitutions, and
  the rest get the flag `no_library_hit`. A `WARNING` line at the start of a run, and at the
  start of `scripts/diagnose_inserts.py`, counts the variants that cannot be called.
* A library in which many variants lie one edit from each other, such as a sequence together
  with its single base substitutions, has two more effects well below that number. A read with
  a substitution error fits a second variant as well as its own and counts 0.5 in `purity`, so
  `low_purity` is set on most barcodes although their calls are right. The counts of unflagged
  barcodes leave these barcodes out (`n_barcodes_main_unflagged`, the `Unflagged` column of
  the viewer, `KEEP = "clean"` in the notebook). The simulation of [step 3](#3-test) with
  `LIB` shows how many right calls of your library are flagged (`flagged and correct`). And a
  variant with many such neighbours, the parent sequence above all, can drop out of the 5 hits
  kept per read (`per_read_top_k`) and of the 20 candidates scored per barcode
  (`max_union_candidates`). Its barcodes are then called as one of the neighbours. Raise both
  settings for such a library, for example to 50 and 100.
* Rows of the library with the same sequence cannot be told apart. Their barcodes are called
  as one of these rows, with a purity of 0.5, the `tie` flag and, from 3 scored reads on, the
  `low_purity` flag. A `WARNING` line at the start of a run counts the rows that repeat an
  earlier sequence.
* A character other than A, C, G and T in a library sequence, such as N or U, matches no base
  of a read and counts as an edit in every comparison. A `WARNING` line at the start of a run
  counts the variants that hold such a character.
* `insert_prefix` covers bases at the start of the library sequences only. If every library
  sequence ends with bases that lie inside a flank, remove those bases from that spacer in
  `ref.gfa`, so that they are cut out with the insert.
* The viewer takes barcodes of up to 53 bits. Section 4 of the notebook and
  `scripts/neighbour_pairs.py` take barcodes of up to 64 bits.

## License

MIT, as in the original repository. See `LICENSE`.
