#!/bin/bash
# ============================================================================
#  STEP 09 — PhaTYP: Single-pass batched lifestyle prediction (Virulent/Temperate)
#  - Skips contigs < 3000 bp safely
#  - Loads DIAMOND DB + PyTorch model ONCE for all pending samples
#  - Writes per-sample <SAMPLE>_prediction.csv + combined_phatyp_predictions.tsv
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

soft_skip_if_empty "$PHATYP_DIR" "PHATYP_DIR is not set in config, skipping Step 09."

if [ ! -x "$PHATYP_PYTHON" ]; then
    echo "ERROR: PHATYP_PYTHON not found at '$PHATYP_PYTHON'." >&2
    exit 1
fi

PHATYP_BIN_DIR="$(dirname "$PHATYP_PYTHON")"
export PATH="$PHATYP_BIN_DIR:$PATH"

mkdir -p "$PHATYP_OUT_DIR" "$TMPDIR"
log "STEP 09: Starting batched PhaTYP lifestyle prediction"

shopt -s nullglob
FASTAS=("$FINAL_GENOMES_DIR"/*_final.fasta)
shopt -u nullglob

if [ ${#FASTAS[@]} -eq 0 ]; then
    echo "ERROR: No final genomes found in $FINAL_GENOMES_DIR." >&2
    exit 1
fi

BATCH_FASTA="$TMPDIR/phatyp_batch_$$.fasta"
BATCH_MID="$TMPDIR/phatyp_mid_$$"
BATCH_OUT="$TMPDIR/phatyp_out_$$.csv"
trap 'rm -rf "$BATCH_FASTA" "$BATCH_MID" "$BATCH_OUT"' EXIT

PENDING_SAMPLES=()
: > "$BATCH_FASTA"

for fasta in "${FASTAS[@]}"; do
    SAMPLE=$(basename "$fasta" _final.fasta)
    OUT_FILE="$PHATYP_OUT_DIR/${SAMPLE}_prediction.csv"

    if [ -s "$OUT_FILE" ]; then
        echo ">> $SAMPLE: already predicted ($OUT_FILE), skipping"
        continue
    fi

    SEQ_LEN=$(grep -v '^>' "$fasta" | tr -d '\n\r ' | wc -c)
    if [ "$SEQ_LEN" -lt 3000 ]; then
        echo "WARN: $SAMPLE contig is only ${SEQ_LEN} bp (< 3000 bp). Marking as NA_short_contig."
        printf "Contig,Pred,Score\n%s,NA_short_contig,0.0\n" "$SAMPLE" > "$OUT_FILE"
        continue
    fi

    PENDING_SAMPLES+=("$SAMPLE")
    awk -v s="$SAMPLE" '
        /^>/ { sub(/^>/, ""); split($0, a, /[ \t]+/); print ">" s "__PT__" a[1]; next }
        { print }
    ' "$fasta" >> "$BATCH_FASTA"
done

if [[ ${#PENDING_SAMPLES[@]} -gt 0 ]]; then
    cd "$PHATYP_DIR"

    PREP_THREAD_ARGS=()
    if "$PHATYP_PYTHON" preprocessing.py --help 2>&1 | grep -q -- '--threads'; then
        PREP_THREAD_ARGS=(--threads "$THREADS")
    fi
    PRED_THREAD_ARGS=()
    if "$PHATYP_PYTHON" PhaTYP.py --help 2>&1 | grep -q -- '--threads'; then
        PRED_THREAD_ARGS=(--threads "$THREADS")
    fi

    log "Running single batched PhaTYP for ${#PENDING_SAMPLES[@]} samples"
    if "$PHATYP_PYTHON" preprocessing.py \
        --contigs "$BATCH_FASTA" \
        --midfolder "$BATCH_MID" \
        "${PREP_THREAD_ARGS[@]}" && \
       [ -s "$BATCH_MID/filtered_contigs.fa" ]; then

        "$PHATYP_PYTHON" PhaTYP.py \
            --midfolder "$BATCH_MID" \
            --out "$BATCH_OUT" \
            "${PRED_THREAD_ARGS[@]}"
    else
        echo "WARN: Batched PhaTYP preprocessing produced no valid contigs."
    fi

    # Split batched CSV back into per-sample CSVs (missing samples marked NA_failed)
    python3 - "$BATCH_OUT" "$PHATYP_OUT_DIR" "${PENDING_SAMPLES[@]}" << 'EOF'
import csv, os, sys
from collections import defaultdict

batch_out, out_dir, pending = sys.argv[1], sys.argv[2], sys.argv[3:]
per_sample = defaultdict(list)
header = ["Contig", "Pred", "Score"]

if os.path.isfile(batch_out) and os.path.getsize(batch_out) > 0:
    with open(batch_out, "r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh)
        first = next(reader, None)
        if first:
            header = first
            for row in reader:
                if not row:
                    continue
                cid = row[0]
                if "__PT__" in cid:
                    sample, orig_id = cid.split("__PT__", 1)
                    row[0] = orig_id
                    per_sample[sample].append(row)

for sample in pending:
    out_csv = os.path.join(out_dir, f"{sample}_prediction.csv")
    tmp_csv = out_csv + ".tmp"
    rows = per_sample.get(sample, [])
    with open(tmp_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        if rows:
            writer.writerow(header)
            writer.writerows(rows)
        else:
            writer.writerow(["Contig", "Pred", "Score"])
            writer.writerow([sample, "NA_failed", "0.0"])
    os.replace(tmp_csv, out_csv)
EOF
fi

# --- Build combined_phatyp_predictions.tsv (consumed by Step 15 master_summary.tsv) ---
python3 - "$PHATYP_OUT_DIR" << 'EOF'
import glob, os, sys
import pandas as pd

out_dir = sys.argv[1]
frames = []
for path in sorted(glob.glob(os.path.join(out_dir, "*_prediction.csv"))):
    if os.path.getsize(path) == 0:
        continue
    sample = os.path.basename(path)[:-len("_prediction.csv")]
    df = pd.read_csv(path)
    if df.empty:
        continue
    df.insert(0, "Sample", sample)
    frames.append(df)

if frames:
    combined = pd.concat(frames, ignore_index=True)
    out_tsv = os.path.join(out_dir, "combined_phatyp_predictions.tsv")
    tmp_tsv = out_tsv + ".tmp"
    combined.to_csv(tmp_tsv, sep="\t", index=False)
    os.replace(tmp_tsv, out_tsv)
    print(f"Combined PhaTYP summary saved to: {out_tsv} ({len(combined)} rows)")
else:
    print("WARN: No PhaTYP prediction CSV files found.")
EOF

log "STEP 09 done -> $PHATYP_OUT_DIR"
