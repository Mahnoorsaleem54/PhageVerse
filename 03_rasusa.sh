#!/bin/bash
# ============================================================================
#  STEP 03 — rasusa: target coverage downsampling (parallelized + resume-safe)
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

if [ "$DOWNSAMPLE" != "true" ]; then
    echo "SKIP: DOWNSAMPLE=false in config, skipping Step 03."
    exit 0
fi

need_tool rasusa "rasusa downsampling"
mkdir -p "$RASUSA_DIR"
RASUSA_JOBS="${RASUSA_JOBS:-4}"
log "STEP 03: Starting rasusa downsampling (jobs=$RASUSA_JOBS, coverage=${COVERAGE}x, genome_size=${GENOME_SIZE})"

shopt -s nullglob
R1_FILES=("$FASTP_DIR"/*_R1.trim.fastq.gz)
shopt -u nullglob

if [ ${#R1_FILES[@]} -eq 0 ]; then
    echo "ERROR: No trimmed reads found in $FASTP_DIR. Run 01_fastp.sh first." >&2
    exit 1
fi

run_one_rasusa() {
    local R1="$1" R2="$2" SAMPLE="$3"
    local OUT_R1="$RASUSA_DIR/${SAMPLE}_R1_downsampled.fastq.gz"
    local OUT_R2="$RASUSA_DIR/${SAMPLE}_R2_downsampled.fastq.gz"

    if [[ -s "$OUT_R1" && -s "$OUT_R2" ]]; then
        echo ">> $SAMPLE: downsampled reads already exist, skipping"
        return 0
    fi

    local TMP_R1="$RASUSA_DIR/${SAMPLE}_R1_downsampled.tmp.fastq.gz"
    local TMP_R2="$RASUSA_DIR/${SAMPLE}_R2_downsampled.tmp.fastq.gz"
    rm -f "$TMP_R1" "$TMP_R2"

    log "Downsampling $SAMPLE"
    if rasusa reads --coverage "$COVERAGE" --genome-size "$GENOME_SIZE" \
        -o "$TMP_R1" -o "$TMP_R2" \
        "$R1" "$R2" > "$RASUSA_DIR/${SAMPLE}.rasusa.log" 2>&1; then
        mv "$TMP_R1" "$OUT_R1"
        mv "$TMP_R2" "$OUT_R2"
        echo ">> $SAMPLE: rasusa complete"
    else
        echo "ERROR: rasusa failed on $SAMPLE (log: $RASUSA_DIR/${SAMPLE}.rasusa.log)" >&2
        rm -f "$TMP_R1" "$TMP_R2"
        return 1
    fi
}

ACTIVE_PIDS=()
FAILED=0
COUNT=0

for R1 in "${R1_FILES[@]}"; do
    R2="${R1/_R1.trim.fastq.gz/_R2.trim.fastq.gz}"
    SAMPLE=$(basename "$R1" _R1.trim.fastq.gz)

    if [ ! -f "$R2" ]; then
        echo "WARNING: R2 not found for $SAMPLE, skipping"
        continue
    fi

    run_one_rasusa "$R1" "$R2" "$SAMPLE" &
    ACTIVE_PIDS+=($!)
    COUNT=$((COUNT + 1))

    while (( ${#ACTIVE_PIDS[@]} >= RASUSA_JOBS )); do
        NEW_PIDS=()
        for pid in "${ACTIVE_PIDS[@]}"; do
            if kill -0 "$pid" 2>/dev/null; then
                NEW_PIDS+=("$pid")
            else
                wait "$pid" || FAILED=1
            fi
        done
        ACTIVE_PIDS=("${NEW_PIDS[@]}")
        (( ${#ACTIVE_PIDS[@]} >= RASUSA_JOBS )) && sleep 1
    done
done

for pid in "${ACTIVE_PIDS[@]}"; do
    wait "$pid" || FAILED=1
done

if [[ "$FAILED" -ne 0 ]]; then
    echo "ERROR: One or more samples failed during rasusa." >&2
    exit 1
fi

log "STEP 03 done — $COUNT samples processed -> $RASUSA_DIR"
