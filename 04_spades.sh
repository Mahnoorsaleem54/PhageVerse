#!/bin/bash
# ============================================================================
#  STEP 04 — SPAdes: genome assembly (--isolate mode, RAM-capped for 7.6 GiB)
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool spades.py "SPAdes assembly"
mkdir -p "$SPADES_DIR" "$CONTIGS_DIR" "$TMPDIR"
SPADES_MEM="${SPADES_MEM:-7}"

if [ "$DOWNSAMPLE" == "true" ] && compgen -G "$RASUSA_DIR/*_R1_downsampled.fastq.gz" >/dev/null; then
    INPUT_DIR="$RASUSA_DIR"
    R1_SUFFIX="_R1_downsampled.fastq.gz"
    R2_SUFFIX="_R2_downsampled.fastq.gz"
else
    INPUT_DIR="$FASTP_DIR"
    R1_SUFFIX="_R1.trim.fastq.gz"
    R2_SUFFIX="_R2.trim.fastq.gz"
fi

log "STEP 04: Starting SPAdes assembly (threads=$THREADS, mem=${SPADES_MEM}G) — input: $INPUT_DIR"

shopt -s nullglob
R1_FILES=("$INPUT_DIR"/*"$R1_SUFFIX")
shopt -u nullglob

if [ ${#R1_FILES[@]} -eq 0 ]; then
    echo "ERROR: No reads found in $INPUT_DIR. Run Step 01 / Step 03 first." >&2
    exit 1
fi

COUNT=0
for R1 in "${R1_FILES[@]}"; do
    SAMPLE=$(basename "$R1" "$R1_SUFFIX")
    R2="${INPUT_DIR}/${SAMPLE}${R2_SUFFIX}"

    if [ ! -f "$R2" ]; then
        echo "WARNING: R2 not found for $SAMPLE, skipping"
        continue
    fi

    if [ -s "$SPADES_DIR/$SAMPLE/contigs.fasta" ]; then
        echo ">> $SAMPLE: already assembled, skipping"
    else
        log "Assembling $SAMPLE"
        rm -rf "$SPADES_DIR/$SAMPLE" "$TMPDIR/spades_${SAMPLE}"
        spades.py \
            --isolate \
            -1 "$R1" -2 "$R2" \
            -t "$THREADS" -m "$SPADES_MEM" \
            --tmp-dir "$TMPDIR/spades_${SAMPLE}" \
            -o "$SPADES_DIR/$SAMPLE"
        rm -rf "$TMPDIR/spades_${SAMPLE}"
    fi

    if [ -s "$SPADES_DIR/$SAMPLE/contigs.fasta" ]; then
        cp "$SPADES_DIR/$SAMPLE/contigs.fasta" "$CONTIGS_DIR/${SAMPLE}.fasta"
        COUNT=$((COUNT + 1))
    else
        echo "WARNING: contigs.fasta was not generated for $SAMPLE — assembly may have failed" >&2
    fi
done

log "STEP 04 done — $COUNT samples assembled -> $CONTIGS_DIR"
