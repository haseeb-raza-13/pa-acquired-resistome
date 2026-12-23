#!/usr/bin/env bash
# Shared configuration for the P. aeruginosa QC -> AMR pipeline.
# Every stage sources this file. Edit here, not in the stage scripts.
#
# Runs inside WSL (Ubuntu-22.04). Compute happens on the Linux ext4 disk because
# reading 16k files over /mnt/c (9p) is several times slower; only the small result
# tables are copied back to the Windows project at the end.

set -euo pipefail

# ---------------------------------------------------------------- paths
WIN_PROJECT="${PA_PROJECT:-$(pwd)}"   # Windows-side project (read-only inputs)
WORK="${PA_WORK:-$HOME/pa_work}"               # Linux-side working directory
FASTA_GZ_SRC="$WIN_PROJECT/fasta"                     # the 16,036 downloaded .fna.gz
METADATA_CSV="$WIN_PROJECT/P_aeruginosa_global_isolates.csv"
PDG_RAW_TSV="$WIN_PROJECT/raw/PDG000000036.1791.amr.metadata.tsv"  # source of the AST phenotypes

export FASTA="$WORK/fasta"           # decompressed .fna, one per isolate (tools need plain FASTA)
REFS="$WORK/refs"             # PAO1 / PA14 / PA7 reference genomes
RESULTS="$WORK/results"       # per-stage output tables
LOGS="$WORK/logs"             # per-stage logs
TMP="$WORK/tmp"

# ---------------------------------------------------------------- compute
THREADS="${PA_THREADS:-16}"        # 18 cores available; leave 2 for the OS
PARALLEL="${PA_PARALLEL:-8}"       # concurrent single-threaded jobs (amrfinder, mlst)
QUAST_BATCH=250                    # assemblies per QUAST invocation

# ---------------------------------------------------------------- conda envs (already on this machine)
CONDA_SH="$(conda info --base)/etc/profile.d/conda.sh"
# Source it here so `conda` (and `conda run`) is on PATH for every stage, including the
# ones that never call activate(). Without this, stages using `conda run` die with
# "conda: command not found" the moment set -e sees the failure.
# shellcheck disable=SC1090
source "$CONDA_SH"
# All envs are project-owned (pa_*); environments/*.yml gives their exact versions.
ENV_QC="pa_qc"                # quast, seqkit, fastANI, minimap2, blast
ENV_CHECKM2="pa_checkm2"      # checkm2
ENV_TYPING="pa_typing"        # amrfinder, mash
ENV_MLST="pa_mlst"            # created by 00_setup.sh (mlst is not installed yet)
# With samtools 1.24, snippy compares version strings numerically -
# it reads "1.24" as lower than its "1.7" minimum and refuses to run. pa_snippy pins
# samtools 1.9, which snippy accepts.
ENV_SNIPPY="pa_snippy"        # snippy 4.4.5 + samtools 1.9
ENV_RGI="pa_rgi"              # created by 00b_setup_amr_tools.sh
ENV_TREE="pa_tree"            # created by 00b: mashtree, fasttree
ENV_R="pa_stats"              # R: tidyverse, lme4, sf, ggplot2, ComplexHeatmap, ggtree

CARD_DIR="$WORK/card"         # CARD database for RGI

export CHECKM2DB="$WORK/db/checkm2/CheckM2_database/uniref100.KO.1.dmnd"

# ---------------------------------------------------------------- QC thresholds
# "Standard surveillance" preset. A genome must satisfy all of these to pass.
# exported so 07_qc_filter.py reads the same values - this file stays the one place
# thresholds are defined.
export MIN_GENOME_BP=6000000
export MAX_GENOME_BP=7500000
export MAX_CONTIGS=500
export MIN_N50=50000
export MIN_COMPLETENESS=95.0
export MAX_CONTAMINATION=5.0
export MIN_ANI=95.0                  # against the closest of PAO1 / PA14 / PA7

# ---------------------------------------------------------------- dereplication
# Mash distance 0.0005 ~ 99.95% ANI: collapses outbreak/clonal near-duplicates
# while keeping genuinely distinct isolates apart.
MASH_K=21
MASH_S=10000                  # sketch size; larger = more accurate distances
MASH_DIST_MAX=0.0005

# ---------------------------------------------------------------- references
# PA7 matters: it is the type strain of the divergent clade 3, ~93-94% ANI to PAO1.
# Species calls use the best ANI across all three so clade 3 is not wrongly rejected.
REF_PAO1_ACC="GCF_000006765.1"   # PAO1  - standard lab reference, clade 1
REF_PA14_ACC="GCF_000014625.1"   # UCBPP-PA14 - clade 2
REF_PA7_ACC="GCF_000017205.1"    # PA7   - clade 3 outlier
MAP_REF="$REFS/PAO1.fna"         # reference used for the mapping stage

# ---------------------------------------------------------------- helpers
activate() {  # activate a conda env by name
    # Some env activation hooks (e.g. openjdk's) reference unset variables, which aborts
    # the script under `set -u`. Relax it for the activation itself, then restore.
    set +u
    # shellcheck disable=SC1090
    source "$CONDA_SH"
    conda activate "$1"
    set -u
}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

need_dirs() { mkdir -p "$FASTA" "$REFS" "$RESULTS" "$LOGS" "$TMP"; }

# Marks a stage finished so run_all.sh can resume without redoing work.
stage_done()    { touch "$WORK/.done_$1"; }
stage_is_done() { [[ -f "$WORK/.done_$1" ]]; }
