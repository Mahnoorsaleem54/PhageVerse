#!/bin/bash
# ============================================================================
#  STEP 06 — CheckV: Single-pass batched CheckV across all pending samples
#  (avoids reloading DIAMOND + HMMER DBs from /mnt/e for every sample),
#  then splits per-sample quality_summary.tsv and selects best contigs.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool checkv "CheckV"
soft_skip_if_empty "$CHECKV_DB" "CHECKV_DB is not set in config, skipping Step 06."
mkdir -p "$CHECKV_DIR" "$TMPDIR"
log "STEP 06: Starting batched CheckV (threads=$THREADS)"

shopt -s nullglob
FASTAS=("$CONTIGS_DIR"/*.fasta)
shopt -u nullglob

if [ ${#FASTAS[@]} -eq 0 ]; then
    echo "ERROR: No contigs found in $CONTIGS_DIR. Run 04_spades.sh first." >&2
    exit 1
fi

BATCH_FASTA="$TMPDIR/checkv_batch_$$.fasta"
BATCH_OUT="$TMPDIR/checkv_batch_out_$$"
trap 'rm -rf "$BATCH_FASTA" "$BATCH_OUT"' EXIT

PENDING_SAMPLES=()
: > "$BATCH_FASTA"

for fasta in "${FASTAS[@]}"; do
    SAMPLE=$(basename "$fasta" .fasta)
    if [[ -s "$CHECKV_DIR/$SAMPLE/quality_summary.tsv" ]]; then
        echo ">> $SAMPLE: CheckV already complete, skipping"
        continue
    fi
    PENDING_SAMPLES+=("$SAMPLE")
    awk -v s="$SAMPLE" '
        /^>/ {
            sub(/^>/, "")
            split($0, a, /[ \t]+/)
            print ">" s "__CHK__" a[1]
            next
        }
        { print }
    ' "$fasta" >> "$BATCH_FASTA"
done

if [[ ${#PENDING_SAMPLES[@]} -gt 0 ]]; then
    log "Running single batched CheckV for ${#PENDING_SAMPLES[@]} samples"
    checkv end_to_end "$BATCH_FASTA" "$BATCH_OUT" -d "$CHECKV_DB" -t "$THREADS"

    python3 - "$BATCH_OUT/quality_summary.tsv" "$CHECKV_DIR" "${PENDING_SAMPLES[@]}" << 'EOF'
import os, sys
from collections import defaultdict

batch_tsv = sys.argv[1]
checkv_dir = sys.argv[2]
pending = sys.argv[3:]

if not os.path.isfile(batch_tsv):
    raise SystemExit(f"ERROR: Batched CheckV output missing: {batch_tsv}")

per_sample = defaultdict(list)
with open(batch_tsv, "r", encoding="utf-8") as fh:
    header = fh.readline()
    for line in fh:
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if "__CHK__" in parts[0]:
            sample, orig_id = parts[0].split("__CHK__", 1)
            parts[0] = orig_id
            per_sample[sample].append("\t".join(parts) + "\n")

for sample in pending:
    sample_dir = os.path.join(checkv_dir, sample)
    os.makedirs(sample_dir, exist_ok=True)
    out_path = os.path.join(sample_dir, "quality_summary.tsv")
    tmp_path = out_path + ".tmp"
    with open(tmp_path, "w", encoding="utf-8") as out:
        out.write(header)
        for row in per_sample.get(sample, []):
            out.write(row)
    os.replace(tmp_path, out_path)
print(f"Split CheckV quality_summary.tsv for {len(pending)} samples.")
EOF
fi

# --- Combine all samples into all_samples_checkv_summary.tsv atomically ---
COMBINED="$CHECKV_DIR/all_samples_checkv_summary.tsv"
COMBINED_TMP="${COMBINED}.tmp"
FIRST=$(find "$CHECKV_DIR" -mindepth 1 -maxdepth 1 -type d -exec test -s "{}/quality_summary.tsv" \; -print | sort | head -1 || true)

if [[ -z "${FIRST:-}" ]]; then
    echo "ERROR: No valid CheckV quality_summary.tsv files found." >&2
    exit 1
fi

head -n 1 "$FIRST/quality_summary.tsv" | awk -F'\t' 'BEGIN{OFS="\t"} {print "Sample", $0}' > "$COMBINED_TMP"
for dir in "$CHECKV_DIR"/*/; do
    sample=$(basename "$dir")
    [[ -s "${dir}quality_summary.tsv" ]] || continue
    tail -n +2 "${dir}quality_summary.tsv" | awk -F'\t' -v s="$sample" 'BEGIN{OFS="\t"} {print s, $0}' >> "$COMBINED_TMP"
done
mv "$COMBINED_TMP" "$COMBINED"
log "Combined CheckV summary -> $COMBINED"

# --- Best contig per sample (quality > completeness > length) ---
python3 - "$COMBINED" "$BEST_CONTIGS_TSV" << 'EOF'
import os, sys
import pandas as pd

checkv_summary, out_tsv = sys.argv[1], sys.argv[2]

QUALITY_RANK = {
    "Complete": 4, "High-quality": 3, "Medium-quality": 2,
    "Low-quality": 1, "Not-determined": 0,
}

df = pd.read_csv(checkv_summary, sep="\t")
df["quality_rank"] = df["checkv_quality"].map(QUALITY_RANK).fillna(0)
df["completeness_num"] = pd.to_numeric(df["completeness"], errors="coerce").fillna(-1)
df["contig_length_num"] = pd.to_numeric(df["contig_length"], errors="coerce").fillna(0)

df_sorted = df.sort_values(
    ["Sample", "quality_rank", "completeness_num", "contig_length_num"],
    ascending=[True, False, False, False],
)
best = df_sorted.groupby("Sample", as_index=False).first()

cols = ["Sample", "contig_id", "contig_length", "checkv_quality", "completeness", "contamination", "warnings"]
best = best[cols]
tmp_out = out_tsv + ".tmp"
best.to_csv(tmp_out, sep="\t", index=False)
os.replace(tmp_out, out_tsv)

print(best.to_string(index=False))
print(f"\nSaved to: {out_tsv}")

flagged = best[~best["checkv_quality"].isin(["Complete", "High-quality"])]
if not flagged.empty:
    print("\n!! Best contig for these samples is not 'Complete'/'High-quality' — please review manually:")
    print(flagged["Sample"].to_string(index=False))
EOF

log "STEP 06 done -> $BEST_CONTIGS_TSV"
