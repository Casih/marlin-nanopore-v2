# Barcode to variant mapping pipeline (v2)
#
# Nanopore reads of a barcoded plasmid pool go in. For every barcode the pipeline reports which
# variant of the designed DNA library it carries, with QC metrics.
#
#   pod5 (per flow cell) -> dorado -> length filter -> GraphAligner (barcode)
#   -> insert extraction and library search per read -> barcode correction -> pooled scoring
#   -> barcode_variant_map.tsv + QC
#
# Run:   snakemake --profile profiles/slurm     (cluster)
# Test:  bash test/run_test.sh                  (local, on simulated reads)

import glob
import os
import re
import shlex
import sys

# A config with a 'runs' key that is passed with --configfile replaces config.yaml (the two are
# not merged). Without such a config, config.yaml is read, and the values of other --configfile
# and --config options are merged into it.
if "runs" not in config:
    configfile: "config.yaml"

# The dorado block is needed only for runs that give pod5_dir. A key without a value counts as
# absent.
DORADO = {k: v for k, v in (config.get("dorado") or {}).items() if v is not None}

# ---------------------------------------------------------------- settings that must be present
REQUIRED = ("out_dir gfa library runs min_readlength max_readlength graphaligner min_identity flank_len "
            "max_flank_err insert_min insert_max per_read_top_k max_candidates merge_ratio "
            "require_variant_match variant_merge_tolerance n_shards max_union_candidates min_reads "
            "purity_flag collision_frac offlib_flag").split()
OPTIONAL = ["pod5_chunk_size", "dorado", "insert_revcomp", "insert_prefix"]
DORADO_KEYS = ["bin", "model", "extra_args", "pre_cmd", "copy_pod5", "partition", "time_min", "slurm_gpu"]
missing = [k for k in REQUIRED if config.get(k) is None]  # a key without a value counts as absent
if "graphaligner" in config:
    missing += [f"graphaligner.{k}" for k in ("preset", "extra_args", "threads")
                if k not in (config["graphaligner"] or {})]
if missing:
    raise ValueError("the config lacks these settings: " + ", ".join(missing) + ". Every setting of config.yaml "
                     "must be present: a config with 'runs' that is passed with --configfile replaces "
                     "config.yaml and is not merged with it")
unknown = [str(k) for k in config if k not in REQUIRED + OPTIONAL]
unknown += [f"dorado.{k}" for k in DORADO if k not in DORADO_KEYS]
if unknown:
    logger.warning("Settings that the pipeline does not know and ignores: " + ", ".join(unknown))


def as_bool(key, value):
    """A setting that is true or false. The texts true and false, in upper or lower case, are read
    as well: that is what --config key=false delivers. Any other value stops the workflow."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str) and value.lower() in ("true", "false"):
        return value.lower() == "true"
    raise ValueError(f"{key} must be true or false, got {value!r}")


# A leading ~ in a path stands for the home folder.
OUT = os.path.normpath(os.path.expanduser(config["out_dir"]))
for key in ("gfa", "library"):
    config[key] = os.path.expanduser(config[key])
for key in ("bin", "model"):
    if DORADO.get(key):
        DORADO[key] = os.path.expanduser(DORADO[key])
SCRIPTS = os.path.join(workflow.basedir, "scripts")
PY = f"python {shlex.quote(SCRIPTS)}"

os.makedirs("logs_slurm", exist_ok=True)

# ---------------------------------------------------------------- orientation of the library
# insert_revcomp and insert_prefix are described in config.yaml. parse_reads.py gets them as
# 0 or 1, and as the bases or '-' for none.
INSERT_REVCOMP = int(as_bool("insert_revcomp", config.get("insert_revcomp", False)))
INSERT_PREFIX = config.get("insert_prefix", "")
INSERT_PREFIX = "" if INSERT_PREFIX is None else str(INSERT_PREFIX)
if not re.fullmatch(r"[ACGTacgt]*", INSERT_PREFIX):
    raise ValueError(f"insert_prefix may hold only the bases A, C, G and T, got {INSERT_PREFIX!r}")
INSERT_PREFIX = INSERT_PREFIX.upper()  # library sequences are upper cased on load

# ---------------------------------------------------------------- read length window
for key in ("min_readlength", "max_readlength"):
    if not re.fullmatch(r"-?\d+", str(config[key])):
        raise ValueError(f"{key} must be a whole number of nt, got {config[key]!r}")
if int(config["min_readlength"]) > int(config["max_readlength"]):
    raise ValueError(f"min_readlength ({config['min_readlength']}) is larger than max_readlength "
                     f"({config['max_readlength']}): no read can pass the length filter")

# ---------------------------------------------------------------- library
# The scripts read the library only after basecalling, so it is read once here. A file that does
# not exist is reported by Snakemake.
sys.path.insert(0, SCRIPTS)
from common import Library, read_library

if os.path.isfile(config["library"]):
    _, LIB_SEQS, LIB_IDS = read_library(config["library"])  # stops when the file cannot be used
    if not LIB_SEQS:
        raise ValueError(f"library CSV {config['library']} has no rows")
    off_prefix = [i for i, s in enumerate(LIB_SEQS) if not s.startswith(INSERT_PREFIX)]
    if off_prefix:
        raise ValueError(f"insert_prefix {INSERT_PREFIX}: {len(off_prefix)} of {len(LIB_SEQS)} library sequences do "
                         f"not start with these bases (first: row {off_prefix[0]}, variant_id "
                         f"{LIB_IDS[off_prefix[0]]})")

# ---------------------------------------------------------------- chunk discovery (static DAG)
FASTQ_PATTERNS = ("*.fastq", "*.fastq.gz", "*.fq", "*.fq.gz")
CHUNKS = {}
if not isinstance(config["runs"], dict) or not config["runs"]:
    raise ValueError("runs: give at least one run, each with pod5_dir or fastq_dir")
for run, spec in config["runs"].items():
    if not isinstance(run, str):
        raise ValueError(f"run {run}: the config reader took the name as a number, a date or a truth value, "
                         "not as text. Write the name in quotes")
    if re.search(r"\s", run):
        raise ValueError(f"run {run!r}: the name of a run may not hold white space")
    if not isinstance(spec, dict):  # an entry without pod5_dir and fastq_dir gets the message below
        spec = {}
    for key in ("fastq_dir", "pod5_dir"):
        if spec.get(key):
            spec[key] = os.path.expanduser(spec[key])
    if spec.get("fastq_dir"):  # takes precedence over pod5_dir
        # the pipeline writes FASTQ files below out_dir; inside fastq_dir they would be found as input
        fastq_real = os.path.realpath(spec["fastq_dir"])
        if os.path.commonpath([fastq_real, os.path.realpath(OUT)]) == fastq_real:
            raise ValueError(f"run {run}: out_dir ({OUT}) lies inside fastq_dir ({spec['fastq_dir']}), so the FASTQ "
                             "files that the pipeline writes would be read as input. Choose an out_dir outside "
                             "that folder")
        files = sorted(f for p in FASTQ_PATTERNS
                       for f in glob.glob(os.path.join(spec["fastq_dir"], "**", p), recursive=True))
        if not files:
            raise ValueError(f"run {run}: no FASTQ files under {spec['fastq_dir']}")
        CHUNKS[run] = {"type": "fastq", "chunks": [[f] for f in files]}
    elif spec.get("pod5_dir"):
        if not (DORADO.get("bin") and DORADO.get("model")):
            raise ValueError(f"run {run}: pod5_dir is basecalled with dorado, so the config needs dorado.bin "
                             "and dorado.model (or give fastq_dir to reuse existing basecalls)")
        files = sorted(glob.glob(os.path.join(spec["pod5_dir"], "**", "*.pod5"), recursive=True))
        if not files:
            raise ValueError(f"run {run}: no .pod5 files under {spec['pod5_dir']}")
        n = int(config.get("pod5_chunk_size") or 10)
        CHUNKS[run] = {"type": "pod5", "chunks": [files[i:i + n] for i in range(0, len(files), n)]}
    else:
        raise ValueError(f"run {run}: give pod5_dir or fastq_dir")

RUN_CHUNK = [(r, str(i)) for r in CHUNKS for i in range(len(CHUNKS[r]["chunks"]))]
RUNS_Z = [r for r, _ in RUN_CHUNK]
CHUNKS_Z = [c for _, c in RUN_CHUNK]
SHARDS = list(range(int(config["n_shards"])))

wildcard_constraints:
    chunk=r"\d+",
    shard=r"\d+",


def zexp(pattern):
    return expand(pattern, zip, run=RUNS_Z, chunk=CHUNKS_Z)


rule all:
    input:
        f"{OUT}/final/barcode_variant_map.tsv",
        f"{OUT}/final/variant_summary.tsv",
        f"{OUT}/final/qc_summary.tsv",
        f"{OUT}/final/qc_plots.png",


# Before the first job of a run the k-mer index of the library is built once in this process, so
# that the warnings of scripts/common.py about the library appear on its terminal.
onstart:
    Library(config["library"])


rule fix_gfa:
    input: config["gfa"]
    output: f"{OUT}/ref.clean.gfa"
    resources: partition="short", time_min=10, mem_mb=1000, cpus=1, optflags=""
    shell: "{PY}/fix_gfa.py {input:q} {output:q}"


rule basecall:
    input: lambda w: CHUNKS[w.run]["chunks"][int(w.chunk)]
    output: f"{OUT}/basecalls/{{run}}/chunk_{{chunk}}.fastq.gz"
    log: f"{OUT}/logs/basecall/{{run}}_{{chunk}}.log"
    wildcard_constraints:
        # a run that gives fastq_dir is never basecalled, also when its files lie in this folder
        run="|".join(re.escape(r) for r in CHUNKS if CHUNKS[r]["type"] == "pod5") or "(?!)",
    params:
        dorado=DORADO.get("bin", ""),
        model=DORADO.get("model", ""),
        extra=DORADO.get("extra_args") or "",
        pre=DORADO.get("pre_cmd") or "true",
        link="cp" if as_bool("dorado.copy_pod5", DORADO.get("copy_pod5", False)) else "ln -s",
    resources:
        partition=DORADO.get("partition", "gpu_quad"),
        time_min=DORADO.get("time_min", 720),
        mem_mb=32000, cpus=4,
        gpu=1,  # limits a local run to one basecalling job: snakemake --cores 8 --resources gpu=1
        optflags=DORADO.get("slurm_gpu", "--gres=gpu:1"),
    shell:
        r"""
        {params.pre}
        [ -x "{params.dorado}" ] || {{ echo "dorado not found or not executable: {params.dorado} (check dorado.bin in config.yaml)" >&2; exit 1; }}
        [ -d "{params.model}" ] || {{ echo "model directory not found: {params.model} (check dorado.model in config.yaml)" >&2; exit 1; }}
        tmp=$(mktemp -d "${{TMPDIR:-/tmp}}/pod5_{wildcards.run}_{wildcards.chunk}.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        i=0
        for f in {input:q}; do
            {params.link} "$(readlink -f "$f")" "$tmp/${{i}}_$(basename "$f")"; i=$((i+1))
        done
        "{params.dorado}" basecaller "{params.model}" "$tmp" --emit-fastq {params.extra} 2> {log:q} \
            | awk 'NR%4==1{{print $1; next}} {{print}}' | gzip -1 > {output:q}
        """


def chunk_fastq(w):
    info = CHUNKS[w.run]
    if info["type"] == "fastq":
        return info["chunks"][int(w.chunk)][0]
    return f"{OUT}/basecalls/{w.run}/chunk_{w.chunk}.fastq.gz"


rule filter_reads:
    input: chunk_fastq
    output:
        fq=f"{OUT}/filtered/{{run}}/chunk_{{chunk}}.fastq.gz",
        stats=f"{OUT}/stats/filter_{{run}}_{{chunk}}.tsv",
    params: lo=config["min_readlength"], hi=config["max_readlength"]
    resources: partition="short", time_min=60, mem_mb=2000, cpus=1, optflags=""
    shell: "{PY}/filter_reads.py {input:q} {output.fq:q} {output.stats:q} {wildcards.run:q} {wildcards.chunk} {params.lo} {params.hi}"


rule graphalign:
    input:
        gfa=f"{OUT}/ref.clean.gfa",
        fq=f"{OUT}/filtered/{{run}}/chunk_{{chunk}}.fastq.gz",
    output: f"{OUT}/gaf/{{run}}/chunk_{{chunk}}.gaf"
    log: f"{OUT}/logs/graphalign/{{run}}_{{chunk}}.log"
    params:
        preset=config["graphaligner"]["preset"],
        extra=config["graphaligner"]["extra_args"] or "",
    threads: config["graphaligner"]["threads"]
    resources: partition="short", time_min=120, mem_mb=4000, cpus=config["graphaligner"]["threads"], optflags=""
    shell:
        "GraphAligner -g {input.gfa:q} -f {input.fq:q} -a {output:q} -x {params.preset} {params.extra} "
        "-t {threads} > {log:q} 2>&1"


rule parse_reads:
    input:
        fq=f"{OUT}/filtered/{{run}}/chunk_{{chunk}}.fastq.gz",
        gaf=f"{OUT}/gaf/{{run}}/chunk_{{chunk}}.gaf",
        gfa=f"{OUT}/ref.clean.gfa",
        lib=config["library"],
    output:
        tsv=f"{OUT}/reads/{{run}}/chunk_{{chunk}}.tsv.gz",
        stats=f"{OUT}/stats/parse_{{run}}_{{chunk}}.tsv",
    params:
        a=config["min_identity"], b=config["flank_len"], c=config["max_flank_err"],
        d=config["insert_min"], e=config["insert_max"], f=config["per_read_top_k"], g=config["max_candidates"],
        h=INSERT_REVCOMP, i=INSERT_PREFIX or "-",
    resources: partition="short", time_min=240, mem_mb=6000, cpus=1, optflags=""
    shell:
        "{PY}/parse_reads.py {input.fq:q} {input.gaf:q} {input.gfa:q} {input.lib:q} {output.tsv:q} {output.stats:q} "
        "{wildcards.run:q} {wildcards.chunk} {params.a} {params.b} {params.c} {params.d} {params.e} {params.f} {params.g} {params.h} {params.i}"


rule correct_barcodes:
    input:
        lib=config["library"],
        reads=zexp(f"{OUT}/reads/{{run}}/chunk_{{chunk}}.tsv.gz"),
    output:
        clusters=f"{OUT}/groups/barcode_clusters.tsv.gz",
        stats=f"{OUT}/groups/correction_stats.tsv",
        shards=expand(f"{OUT}/groups/shard_{{shard}}.tsv.gz", shard=SHARDS),
    params:
        d=f"{OUT}/groups", n=config["n_shards"], r=config["merge_ratio"],
        t=config["variant_merge_tolerance"], p=int(as_bool("require_variant_match", config["require_variant_match"])),
    resources: partition="short", time_min=240, mem_mb=64000, cpus=1, optflags=""
    shell: "{PY}/correct_barcodes.py {input.lib:q} {params.d:q} {params.n} {params.r} {params.t} {params.p} {input.reads:q}"


rule score_shard:
    input:
        shard=f"{OUT}/groups/shard_{{shard}}.tsv.gz",
        lib=config["library"],
    output: f"{OUT}/scored/shard_{{shard}}.tsv"
    params:
        m=config["min_reads"], p=config["purity_flag"], o=config["offlib_flag"],
        c=config["collision_frac"], u=config["max_union_candidates"],
    resources: partition="short", time_min=240, mem_mb=8000, cpus=1, optflags=""
    shell: "{PY}/score_shard.py {input.shard:q} {input.lib:q} {output:q} {params.m} {params.p} {params.o} {params.c} {params.u}"


rule report:
    input:
        lib=config["library"],
        corr=f"{OUT}/groups/correction_stats.tsv",
        fstats=zexp(f"{OUT}/stats/filter_{{run}}_{{chunk}}.tsv"),
        pstats=zexp(f"{OUT}/stats/parse_{{run}}_{{chunk}}.tsv"),
        scored=expand(f"{OUT}/scored/shard_{{shard}}.tsv", shard=SHARDS),
    output:
        f"{OUT}/final/barcode_variant_map.tsv",
        f"{OUT}/final/variant_summary.tsv",
        f"{OUT}/final/qc_summary.tsv",
        f"{OUT}/final/qc_plots.png",
    params:
        d=f"{OUT}/final", nf=len(RUN_CHUNK), ns=len(SHARDS),
    resources: partition="short", time_min=60, mem_mb=16000, cpus=1, optflags=""
    shell:
        "{PY}/report.py {input.lib:q} {input.corr:q} {params.d:q} {params.nf} {params.nf} {params.ns} "
        "{input.fstats:q} {input.pstats:q} {input.scored:q}"
