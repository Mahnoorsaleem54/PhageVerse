#!/bin/bash
# ============================================================================
#  STEP 13 — taxmyphage: ICTV-style taxonomy (parallelized safely for 8c/7.6G)
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

CONDA_ENV_BIN="${CONDA_ENV_BIN:-/home/mahnoorhamza/miniconda3/envs/phage_pipeline/bin}"
if [[ -d "$CONDA_ENV_BIN" ]]; then
    export PATH="$CONDA_ENV_BIN:$PATH"
    hash -r
fi

TAXMYPHAGE_BIN="$(command -v taxmyphage || true)"
PYTHON_BIN="$(command -v python3 || true)"
if [[ -z "$TAXMYPHAGE_BIN" || ! -x "$TAXMYPHAGE_BIN" ]]; then
    echo "ERROR: taxmyphage binary not found." >&2
    exit 1
fi

export TMPDIR="${TMP_DIR:-$PROJECT_DIR/_tmp}"
mkdir -p "$TAXMYPHAGE_DIR" "$TMPDIR"

# Concurrency budget: 2 parallel samples x 4 threads fits comfortably in 7.6 GiB RAM
TAXMYPHAGE_JOBS="${TAXMYPHAGE_JOBS:-2}"
TAX_THREADS=$(( ${THREADS:-8} / TAXMYPHAGE_JOBS ))
(( TAX_THREADS < 1 )) && TAX_THREADS=1

log "STEP 13: Starting taxmyphage (jobs=$TAXMYPHAGE_JOBS, threads/job=$TAX_THREADS)"

TAXMYPHAGE_DB_DIR="$("$PYTHON_BIN" -c "import taxmyphage, os; print(os.path.join(os.path.dirname(taxmyphage.__file__), 'database'))" 2>/dev/null || true)"
if [[ -z "$TAXMYPHAGE_DB_DIR" || ! -f "$TAXMYPHAGE_DB_DIR/VMR.xlsx" ]]; then
    log "taxmyphage reference database not found — running 'taxmyphage install'"
    "$TAXMYPHAGE_BIN" install
fi

THREAD_ARGS=()
if "$TAXMYPHAGE_BIN" run --help 2>&1 | grep -qE '(^|[[:space:]])-t([[:space:],]|$)'; then
    THREAD_ARGS=(-t "$TAX_THREADS")
fi

shopt -s nullglob
FASTAS=("$FINAL_GENOMES_DIR"/*_final.fasta)
shopt -u nullglob

if [[ ${#FASTAS[@]} -eq 0 ]]; then
    echo "ERROR: No final genomes found in $FINAL_GENOMES_DIR." >&2
    exit 1
fi

run_one_taxmyphage() {
    local fasta="$1"
    local sample out_dir
    sample="$(basename "$fasta" _final.fasta)"
    out_dir="$TAXMYPHAGE_DIR/$sample"

    if [[ -s "$out_dir/Summary_taxonomy.tsv" ]]; then
        echo ">> $sample: already complete, skipping"
        return 0
    fi

    log "taxmyphage: $sample"
    rm -rf "$out_dir"
    if ! "$TAXMYPHAGE_BIN" run -i "$fasta" -o "$out_dir" "${THREAD_ARGS[@]}" > "$TAXMYPHAGE_DIR/${sample}.log" 2>&1; then
        echo "WARN: taxmyphage failed on $sample (log: $TAXMYPHAGE_DIR/${sample}.log) — continuing." >&2
    fi
}

ACTIVE_PIDS=()
for fasta in "${FASTAS[@]}"; do
    run_one_taxmyphage "$fasta" &
    ACTIVE_PIDS+=($!)

    while (( ${#ACTIVE_PIDS[@]} >= TAXMYPHAGE_JOBS )); do
        NEW_PIDS=()
        for pid in "${ACTIVE_PIDS[@]}"; do
            if kill -0 "$pid" 2>/dev/null; then
                NEW_PIDS+=("$pid")
            else
                wait "$pid" || true
            fi
        done
        ACTIVE_PIDS=("${NEW_PIDS[@]}")
        (( ${#ACTIVE_PIDS[@]} >= TAXMYPHAGE_JOBS )) && sleep 1
    done
done
for pid in "${ACTIVE_PIDS[@]}"; do
    wait "$pid" || true
done

# Combine all samples into one TSV atomically
COMBINED="$TAXMYPHAGE_DIR/all_samples_taxonomy.tsv"
COMBINED_TMP="${COMBINED}.tmp"
FIRST=$(find "$TAXMYPHAGE_DIR" -mindepth 1 -maxdepth 1 -type d -exec test -s "{}/Summary_taxonomy.tsv" \; -print | sort | head -1 || true)

if [[ -n "${FIRST:-}" ]]; then
    head -n 1 "$FIRST/Summary_taxonomy.tsv" | awk -F'\t' 'BEGIN{OFS="\t"} {print "Sample", $0}' > "$COMBINED_TMP"
    for dir in "$TAXMYPHAGE_DIR"/*/; do
        sample=$(basename "$dir")
        [[ -s "${dir}Summary_taxonomy.tsv" ]] || continue
        tail -n +2 "${dir}Summary_taxonomy.tsv" | awk -F'\t' -v s="$sample" 'BEGIN{OFS="\t"} {print s, $0}' >> "$COMBINED_TMP"
    done
    mv "$COMBINED_TMP" "$COMBINED"
    log "STEP 13 done -> $COMBINED"
else
    echo "WARN: No taxmyphage results found to combine."
fi
