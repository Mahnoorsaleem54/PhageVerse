#!/bin/bash
# ============================================================================
#  STEP 01 — fastp: quality/adapter trimming (parallelized + resume-safe)
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool fastp "fastp trimming"
mkdir -p "$FASTP_DIR"

FASTP_JOBS="${FASTP_JOBS:-2}"
FASTP_THREADS=$(( THREADS / FASTP_JOBS ))
(( FASTP_THREADS < 1 )) && FASTP_THREADS=1

log "STEP 01: Starting fastp trimming (jobs=$FASTP_JOBS, threads/job=$FASTP_THREADS) — input: $FASTQ_DIR"

shopt -s nullglob
R1_FILES=("$FASTQ_DIR"/*_R1_001.fastq.gz "$FASTQ_DIR"/*_R1_001.fastq \
          "$FASTQ_DIR"/*_R1.fastq.gz "$FASTQ_DIR"/*_R1.fastq \
          "$FASTQ_DIR"/*_1.fastq.gz "$FASTQ_DIR"/*_1.fastq)
shopt -u nullglob

if [ ${#R1_FILES[@]} -eq 0 ]; then
    echo "ERROR: No R1 FASTQ files found in FASTQ_DIR ($FASTQ_DIR)." >&2
    exit 1
fi

run_one_fastp() {
    local R1="$1" R2="$2" SAMPLE="$3"
    local OUT_R1="$FASTP_DIR/${SAMPLE}_R1.trim.fastq.gz"
    local OUT_R2="$FASTP_DIR/${SAMPLE}_R2.trim.fastq.gz"
    local OUT_JSON="$FASTP_DIR/${SAMPLE}.fastp.json"
    local OUT_HTML="$FASTP_DIR/${SAMPLE}.fastp.html"

    if [[ -s "$OUT_R1" && -s "$OUT_R2" && -s "$OUT_JSON" ]]; then
        echo ">> $SAMPLE: trimmed outputs already exist, skipping"
        return 0
    fi

    local TMP_R1="$FASTP_DIR/${SAMPLE}_R1.trim.tmp.fastq.gz"
    local TMP_R2="$FASTP_DIR/${SAMPLE}_R2.trim.tmp.fastq.gz"
    local TMP_JSON="$FASTP_DIR/${SAMPLE}.fastp.tmp.json"
    local TMP_HTML="$FASTP_DIR/${SAMPLE}.fastp.tmp.html"
    rm -f "$TMP_R1" "$TMP_R2" "$TMP_JSON" "$TMP_HTML"

    log "fastp: $SAMPLE"
    if fastp \
        -i "$R1" -I "$R2" \
        -o "$TMP_R1" -O "$TMP_R2" \
        --detect_adapter_for_pe \
        --cut_front --cut_tail \
        --cut_window_size 4 --cut_mean_quality 20 \
        --qualified_quality_phred 20 \
        --length_required "$MIN_LEN" \
        --n_base_limit 5 \
        --json "$TMP_JSON" \
        --html "$TMP_HTML" \
        --thread "$FASTP_THREADS" > "$FASTP_DIR/${SAMPLE}.fastp.log" 2>&1; then
        mv "$TMP_R1" "$OUT_R1"
        mv "$TMP_R2" "$OUT_R2"
        mv "$TMP_JSON" "$OUT_JSON"
        mv "$TMP_HTML" "$OUT_HTML"
        echo ">> $SAMPLE: fastp complete"
    else
        echo "ERROR: fastp failed on $SAMPLE (log: $FASTP_DIR/${SAMPLE}.fastp.log)" >&2
        rm -f "$TMP_R1" "$TMP_R2" "$TMP_JSON" "$TMP_HTML"
        return 1
    fi
}

ACTIVE_PIDS=()
FAILED=0
COUNT=0

for R1 in "${R1_FILES[@]}"; do
    base=$(basename "$R1")
    SAMPLE=""; R2=""

    case "$base" in
        *_R1_001.fastq.gz) SAMPLE="${base%_R1_001.fastq.gz}"; R2="${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}" ;;
        *_R1_001.fastq)    SAMPLE="${base%_R1_001.fastq}";    R2="${R1/_R1_001.fastq/_R2_001.fastq}" ;;
        *_R1.fastq.gz)     SAMPLE="${base%_R1.fastq.gz}";     R2="${R1/_R1.fastq.gz/_R2.fastq.gz}" ;;
        *_R1.fastq)        SAMPLE="${base%_R1.fastq}";        R2="${R1/_R1.fastq/_R2.fastq}" ;;
        *_1.fastq.gz)      SAMPLE="${base%_1.fastq.gz}";      R2="${R1/_1.fastq.gz/_2.fastq.gz}" ;;
        *_1.fastq)         SAMPLE="${base%_1.fastq}";         R2="${R1/_1.fastq/_2.fastq}" ;;
        *) echo "SKIP: $base -> unrecognized naming pattern"; continue ;;
    esac

    if [ ! -f "$R2" ]; then
        echo "WARNING: R2 file not found for $SAMPLE ($R2) — skipping"
        continue
    fi

    run_one_fastp "$R1" "$R2" "$SAMPLE" &
    ACTIVE_PIDS+=($!)
    COUNT=$((COUNT + 1))

    while (( ${#ACTIVE_PIDS[@]} >= FASTP_JOBS )); do
        NEW_PIDS=()
        for pid in "${ACTIVE_PIDS[@]}"; do
            if kill -0 "$pid" 2>/dev/null; then
                NEW_PIDS+=("$pid")
            else
                wait "$pid" || FAILED=1
            fi
        done
        ACTIVE_PIDS=("${NEW_PIDS[@]}")
        (( ${#ACTIVE_PIDS[@]} >= FASTP_JOBS )) && sleep 1
    done
done

for pid in "${ACTIVE_PIDS[@]}"; do
    wait "$pid" || FAILED=1
done

if [[ "$FAILED" -ne 0 ]]; then
    echo "ERROR: One or more samples failed during fastp." >&2
    exit 1
fi

log "STEP 01 done — $COUNT samples processed -> $FASTP_DIR"
