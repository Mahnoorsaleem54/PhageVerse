#!/bin/bash
# ============================================================================
#  00_config.sh — MASTER CONFIG FILE (tuned for WSL2: 8 cores / 7.6 GiB RAM)
#  Every script sources this file. Only configure your values here.
# ============================================================================

export PYTHONNOUSERSITE=1

# ----------------------------------------------------------------------------
# 1) ONLY UPDATE THIS LINE FOR EACH NEW RUN / SAMPLE BATCH
# ----------------------------------------------------------------------------
FASTQ_DIR="${FASTQ_DIR:-/mnt/f/fats_pipeline_6122026/test_fastq}"

# ----------------------------------------------------------------------------
# 2) Base output directory ("pipeline_output" inside this script's folder)
# ----------------------------------------------------------------------------
DEFAULT_PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/pipeline_output"
PROJECT_DIR="${PROJECT_DIR:-$DEFAULT_PROJECT_DIR}"
TMP_DIR="$PROJECT_DIR/_tmp"
export TMPDIR="$TMP_DIR"

# ----------------------------------------------------------------------------
# 3) DATABASES / EXTERNAL TOOLS (set once; leave empty to skip step)
# ----------------------------------------------------------------------------
CHECKV_DB="/mnt/e/phages/databases/checkv-db-v1.5"
PHAROKKA_DB="/mnt/e/phages/databases/pharokka_db"
KRAKEN2_DB="/mnt/e/phages/databases/k2_standard"
BLAST_VIRAL_DB="$HOME/blastdb/refseq_viral/viral_refseq_db"
SKANI_DB="$HOME/blastdb/refseq_viral/skani_db"
PHATYP_DIR="/mnt/e/phages/PhaTYP-main"

CONDA_BASE="$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")"
PHATYP_PYTHON="$CONDA_BASE/envs/phatyp_env/bin/python"
REFERENCE_DIR="/mnt/e/phages/dr.yogesh/testing/fasta/"

# --- INPHARED2 Database Paths ---
INPHARED_DIR="/mnt/f/inphared/INPHARED2"
INPHARED_SKANI_DB="${INPHARED_DIR}/inphared_skani_db"
INPHARED_META="${INPHARED_DIR}/20261206_170856_inphared2_filtered_genomes.tsv"

# ----------------------------------------------------------------------------
# 4) ANALYSIS & RESOURCE PARAMETERS (safe defaults for 8 cores / 7.6 GiB RAM)
# ----------------------------------------------------------------------------
THREADS="${THREADS:-8}"
SPADES_MEM="${SPADES_MEM:-7}"               # GiB cap for SPAdes (safe on 7.6 GiB RAM + 2 GiB swap)
FASTP_JOBS=2               # 2 parallel fastp jobs x 4 threads
RASUSA_JOBS=4              # 4 parallel single-threaded rasusa jobs
QUAST_JOBS=2               # 2 parallel QUAST jobs x 4 threads
TAXMYPHAGE_JOBS=2          # 2 parallel taxmyphage jobs x 4 threads

GENOME_SIZE="45k"          # rasusa target phage genome size
COVERAGE=100               # rasusa target coverage
MIN_LEN=50                 # fastp minimum read length
DOWNSAMPLE=true            # Set to false to skip rasusa downsampling
TERMINAL_TRIM_BP=0         # Set after Step 07 circularity check (0 = skip trimming)
FORCE_FINAL_CHECKV=false   # Set to true to run Step 07b CheckV even when TERMINAL_TRIM_BP=0

KRAKEN_MODE="genomes"      # "genomes" (final FASTAs) or "reads" (trimmed FASTQs)
KRAKEN_MMAP=1              # 1 = --memory-mapping (safe for 7.6 GiB RAM)

# ----------------------------------------------------------------------------
# Derived output folders (aligned with Steps 01–15)
# ----------------------------------------------------------------------------
FASTP_DIR="$PROJECT_DIR/01_fastp"
FASTQC_DIR="$PROJECT_DIR/02_fastqc"
FASTQC_RAW_DIR="$FASTQC_DIR/raw"
FASTQC_TRIM_DIR="$FASTQC_DIR/trimmed"
RASUSA_DIR="$PROJECT_DIR/03_rasusa"
SPADES_DIR="$PROJECT_DIR/04_spades"
CONTIGS_DIR="$PROJECT_DIR/04_all_contigs"
QUAST_DIR="$PROJECT_DIR/05_quast"
CHECKV_DIR="$PROJECT_DIR/06_checkv"
BEST_CONTIGS_TSV="$CHECKV_DIR/best_contigs.tsv"
FINAL_GENOMES_DIR="$PROJECT_DIR/07_final_genomes"
CIRC_DIR="$PROJECT_DIR/07_circularity_check"
CHECKV_FINAL_DIR="$PROJECT_DIR/07_checkv_final"
PHAROKKA_DIR="$PROJECT_DIR/08_pharokka"
PHATYP_OUT_DIR="$PROJECT_DIR/09_phatyp"
BLAST_DIR="$PROJECT_DIR/10_blast_closest_relative"
SKANI_DIR="$PROJECT_DIR/11_skani"
KRAKEN_DIR="$PROJECT_DIR/12_kraken2"
TAXMYPHAGE_DIR="$PROJECT_DIR/13_taxmyphage"
SAFETY_DIR="$PROJECT_DIR/14_therapy_safety"
SUMMARY_DIR="$PROJECT_DIR/15_summary"

mkdir -p "$PROJECT_DIR" "$TMP_DIR"

log() { echo -e "\n[$(date +'%H:%M:%S')] >>> $1"; }

need_tool() {
    if ! command -v "$1" >/dev/null 2>&1; then
        echo "ERROR: '$1' was not found in PATH. Please activate the conda environment or install the tool first." >&2
        echo "Step '$2' cannot run without it." >&2
        exit 1
    fi
}

soft_skip_if_empty() {
    if [ -z "$1" ]; then
        echo "SKIP: $2"
        exit 0
    fi
}
