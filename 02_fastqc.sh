#!/bin/bash
# ============================================================================
#  STEP 02 — FastQC: Quality reports for raw and trimmed reads (resume-safe)
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool fastqc "FastQC"
mkdir -p "$FASTQC_RAW_DIR" "$FASTQC_TRIM_DIR" "$TMPDIR"
log "STEP 02: Starting FastQC (threads=$THREADS)"

collect_pending_fastqc() {
    local outdir="$1"
    shift
    PENDING=()
    local f base prefix
    for f in "$@"; do
        base="$(basename "$f")"
        prefix="$base"
        prefix="${prefix%.fastq.gz}"
        prefix="${prefix%.fq.gz}"
        prefix="${prefix%.fastq}"
        prefix="${prefix%.fq}"
        if [[ ! -s "$outdir/${prefix}_fastqc.zip" ]]; then
            PENDING+=("$f")
        fi
    done
}

shopt -s nullglob
RAW_FILES=("$FASTQ_DIR"/*.fastq.gz "$FASTQ_DIR"/*.fastq "$FASTQ_DIR"/*.fq.gz "$FASTQ_DIR"/*.fq)
TRIM_FILES=("$FASTP_DIR"/*.trim.fastq.gz "$FASTP_DIR"/*.trim.fastq)
shopt -u nullglob

if [ ${#RAW_FILES[@]} -eq 0 ]; then
    echo "WARNING: No FASTQ files found in $FASTQ_DIR — skipping raw FastQC."
else
    collect_pending_fastqc "$FASTQC_RAW_DIR" "${RAW_FILES[@]}"
    if [ ${#PENDING[@]} -eq 0 ]; then
        echo ">> Raw FastQC: all ${#RAW_FILES[@]} files already complete, skipping."
    else
        log "FastQC: raw reads (${#PENDING[@]}/${#RAW_FILES[@]} pending)"
        fastqc -o "$FASTQC_RAW_DIR" --dir "$TMPDIR" -t "$THREADS" -q "${PENDING[@]}"
    fi
fi

if [ ${#TRIM_FILES[@]} -eq 0 ]; then
    echo "WARNING: No trimmed FASTQ files found in $FASTP_DIR — skipping trimmed FastQC."
else
    collect_pending_fastqc "$FASTQC_TRIM_DIR" "${TRIM_FILES[@]}"
    if [ ${#PENDING[@]} -eq 0 ]; then
        echo ">> Trimmed FastQC: all ${#TRIM_FILES[@]} files already complete, skipping."
    else
        log "FastQC: trimmed reads (${#PENDING[@]}/${#TRIM_FILES[@]} pending)"
        fastqc -o "$FASTQC_TRIM_DIR" --dir "$TMPDIR" -t "$THREADS" -q "${PENDING[@]}"
    fi
fi

log "STEP 02 done -> $FASTQC_DIR (raw/ + trimmed/)"
