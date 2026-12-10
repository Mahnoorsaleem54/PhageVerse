#!/bin/bash
# ============================================================================
#  STEP 05 — QUAST: assembly quality stats (parallelized + resume-safe)
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool quast.py "QUAST"
mkdir -p "$QUAST_DIR"

QUAST_JOBS="${QUAST_JOBS:-2}"
QUAST_THREADS=$(( THREADS / QUAST_JOBS ))
(( QUAST_THREADS < 1 )) && QUAST_THREADS=1

log "STEP 05: Starting QUAST (jobs=$QUAST_JOBS, threads/job=$QUAST_THREADS)"

shopt -s nullglob
FASTAS=("$CONTIGS_DIR"/*.fasta)
shopt -u nullglob

if [ ${#FASTAS[@]} -eq 0 ]; then
    echo "ERROR: No contigs found in $CONTIGS_DIR. Run 04_spades.sh first." >&2
    exit 1
fi

run_one_quast() {
    local fasta="$1"
    local SAMPLE REF
    SAMPLE=$(basename "$fasta" .fasta)
    REF="${REFERENCE_DIR:-}/${SAMPLE}.fasta"

    if [[ -s "$QUAST_DIR/$SAMPLE/transposed_report.tsv" ]]; then
        echo ">> $SAMPLE: QUAST already complete, skipping"
        return 0
    fi

    log "QUAST: $SAMPLE"
    rm -rf "$QUAST_DIR/$SAMPLE"
    if [ -n "${REFERENCE_DIR:-}" ] && [ -f "$REF" ]; then
        quast.py "$fasta" -r "$REF" -o "$QUAST_DIR/$SAMPLE" -t "$QUAST_THREADS" > "$QUAST_DIR/${SAMPLE}.quast.log" 2>&1
    else
        quast.py "$fasta" -o "$QUAST_DIR/$SAMPLE" -t "$QUAST_THREADS" > "$QUAST_DIR/${SAMPLE}.quast.log" 2>&1
    fi
}

ACTIVE_PIDS=()
FAILED=0
for fasta in "${FASTAS[@]}"; do
    run_one_quast "$fasta" &
    ACTIVE_PIDS+=($!)

    while (( ${#ACTIVE_PIDS[@]} >= QUAST_JOBS )); do
        NEW_PIDS=()
        for pid in "${ACTIVE_PIDS[@]}"; do
            if kill -0 "$pid" 2>/dev/null; then
                NEW_PIDS+=("$pid")
            else
                wait "$pid" || FAILED=1
            fi
        done
        ACTIVE_PIDS=("${NEW_PIDS[@]}")
        (( ${#ACTIVE_PIDS[@]} >= QUAST_JOBS )) && sleep 1
    done
done

for pid in "${ACTIVE_PIDS[@]}"; do
    wait "$pid" || FAILED=1
done

if [[ "$FAILED" -ne 0 ]]; then
    echo "WARNING: Some samples failed during QUAST (logs: $QUAST_DIR/*.quast.log)." >&2
fi

if ! python3 - "$QUAST_DIR" << 'EOF'
import sys, glob, os
import pandas as pd

quast_dir = sys.argv[1]
combined = None

for report in sorted(glob.glob(os.path.join(quast_dir, "*", "transposed_report.tsv"))):
    sample = os.path.basename(os.path.dirname(report))
    df = pd.read_csv(report, sep="\t")
    df.insert(0, "Sample", sample)
    combined = df if combined is None else pd.concat([combined, df], ignore_index=True)

if combined is not None:
    out = os.path.join(quast_dir, "combined_quast_report.tsv")
    tmp = out + ".tmp"
    combined.to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, out)
    print(f"Combined QUAST report saved to: {out}")
else:
    print("No QUAST reports found to combine.")
EOF
then
    echo "WARNING: Failed to create combined_quast_report.tsv. Individual reports are still available."
fi

log "STEP 05 done -> $QUAST_DIR"
