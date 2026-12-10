#!/bin/bash
# ============================================================================
#  STEP 07 — Best contig extraction + circularity check + optional terminal trim
#  Step 07b (re-CheckV) only runs when TERMINAL_TRIM_BP > 0
#  (or when FORCE_FINAL_CHECKV=true in config), and runs in a single-pass batch.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool samtools "final genome extraction"
need_tool seqkit "circularity check / trimming"
mkdir -p "$FINAL_GENOMES_DIR" "$CIRC_DIR" "$TMPDIR"

if [ ! -s "$BEST_CONTIGS_TSV" ]; then
    echo "ERROR: $BEST_CONTIGS_TSV not found. Run 06_checkv_and_select_best.sh first." >&2
    exit 1
fi

log "STEP 07a: Extracting best contig for each sample (TERMINAL_TRIM_BP=${TERMINAL_TRIM_BP:-0})"

while IFS=$'\t' read -r SAMPLE CONTIG_ID LENGTH QUALITY COMPLETENESS CONTAM WARN; do
    SAMPLE="${SAMPLE%$'\r'}"
    CONTIG_ID="${CONTIG_ID%$'\r'}"
    [[ -n "$SAMPLE" && -n "$CONTIG_ID" ]] || continue

    ASSEMBLY="$CONTIGS_DIR/${SAMPLE}.fasta"
    RAW_FASTA="$FINAL_GENOMES_DIR/${SAMPLE}_raw.fasta"
    FINAL_FASTA="$FINAL_GENOMES_DIR/${SAMPLE}_final.fasta"

    if [ ! -s "$ASSEMBLY" ]; then
        echo "WARNING: $ASSEMBLY not found, skipping $SAMPLE"
        continue
    fi

    if [[ ! -f "${ASSEMBLY}.fai" || "$ASSEMBLY" -nt "${ASSEMBLY}.fai" ]]; then
        samtools faidx "$ASSEMBLY"
    fi

    echo ">> $SAMPLE -> $CONTIG_ID (quality: $QUALITY, completeness: $COMPLETENESS%)"
    samtools faidx "$ASSEMBLY" "$CONTIG_ID" > "$RAW_FASTA"
    sed -i "1s/.*/>${SAMPLE}|${CONTIG_ID}/" "$RAW_FASTA"

    # Circularity check: compare first and last 200 bp
    seqkit subseq -r 1:200 "$RAW_FASTA" > "$CIRC_DIR/${SAMPLE}_start.fasta" 2>/dev/null || true
    seqkit subseq -r -200:-1 "$RAW_FASTA" > "$CIRC_DIR/${SAMPLE}_end.fasta" 2>/dev/null || true
    if command -v blastn >/dev/null 2>&1 && [ -s "$CIRC_DIR/${SAMPLE}_start.fasta" ] && [ -s "$CIRC_DIR/${SAMPLE}_end.fasta" ]; then
        blastn -query "$CIRC_DIR/${SAMPLE}_start.fasta" -subject "$CIRC_DIR/${SAMPLE}_end.fasta" \
            -outfmt 6 > "$CIRC_DIR/${SAMPLE}_circ.txt" || true
    fi

    # Terminal repeat trim (seqkit end index is inclusive, so trimming N bp ends at -(N+1))
    if [[ "${TERMINAL_TRIM_BP:-0}" =~ ^[0-9]+$ ]] && [ "${TERMINAL_TRIM_BP:-0}" -gt 0 ]; then
        END_POS=$((TERMINAL_TRIM_BP + 1))
        seqkit subseq -r "1:-${END_POS}" "$RAW_FASTA" > "${FINAL_FASTA}.tmp"
        mv "${FINAL_FASTA}.tmp" "$FINAL_FASTA"
    else
        mv "$RAW_FASTA" "$FINAL_FASTA"
    fi
    rm -f "$RAW_FASTA"
done < <(tail -n +2 "$BEST_CONTIGS_TSV")

echo ""
echo "NOTE: Inspect 07_circularity_check/*_circ.txt files — if a terminal repeat"
echo "(DTR) overlap is found, set TERMINAL_TRIM_BP in 00_config.sh and re-run Step 07."

# --- Step 07b: Batched CheckV validation only when genomes were trimmed (or forced) ---
if [[ "${TERMINAL_TRIM_BP:-0}" -gt 0 || "${FORCE_FINAL_CHECKV:-false}" == "true" ]]; then
    if command -v checkv >/dev/null 2>&1 && [ -n "${CHECKV_DB:-}" ]; then
        log "STEP 07b: Batched final CheckV validation"
        mkdir -p "$CHECKV_FINAL_DIR"

        BATCH_FASTA="$TMPDIR/checkv_final_batch_$$.fasta"
        BATCH_OUT="$TMPDIR/checkv_final_out_$$"
        trap 'rm -rf "$BATCH_FASTA" "$BATCH_OUT"' EXIT

        PENDING=()
        : > "$BATCH_FASTA"
        shopt -s nullglob
        for fasta in "$FINAL_GENOMES_DIR"/*_final.fasta; do
            SAMPLE=$(basename "$fasta" _final.fasta)
            [[ -s "$CHECKV_FINAL_DIR/$SAMPLE/quality_summary.tsv" ]] && continue
            PENDING+=("$SAMPLE")
            awk -v s="$SAMPLE" '
                /^>/ { sub(/^>/, ""); split($0, a, /[ \t]+/); print ">" s "__CHK__" a[1]; next }
                { print }
            ' "$fasta" >> "$BATCH_FASTA"
        done
        shopt -u nullglob

        if [[ ${#PENDING[@]} -gt 0 ]]; then
            checkv end_to_end "$BATCH_FASTA" "$BATCH_OUT" -d "$CHECKV_DB" -t "$THREADS"
            python3 - "$BATCH_OUT/quality_summary.tsv" "$CHECKV_FINAL_DIR" "${PENDING[@]}" << 'EOF'
import os, sys
from collections import defaultdict

batch_tsv, out_dir, pending = sys.argv[1], sys.argv[2], sys.argv[3:]
per_sample = defaultdict(list)
with open(batch_tsv, "r", encoding="utf-8") as fh:
    header = fh.readline()
    for line in fh:
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if "__CHK__" in parts[0]:
            s, orig = parts[0].split("__CHK__", 1)
            parts[0] = orig
            per_sample[s].append("\t".join(parts) + "\n")

for s in pending:
    sdir = os.path.join(out_dir, s)
    os.makedirs(sdir, exist_ok=True)
    out = os.path.join(sdir, "quality_summary.tsv")
    with open(out + ".tmp", "w", encoding="utf-8") as fh:
        fh.write(header)
        for row in per_sample.get(s, []):
            fh.write(row)
    os.replace(out + ".tmp", out)
EOF
        else
            echo ">> Step 07b: all final genomes are already validated, skipping"
        fi
    else
        echo "SKIP: CheckV final validation (checkv or CHECKV_DB missing)."
    fi
else
    echo "SKIP: Step 07b CheckV (TERMINAL_TRIM_BP=0 — genomes are identical to Step 06; set FORCE_FINAL_CHECKV=true to run anyway)."
fi

log "STEP 07 done -> $FINAL_GENOMES_DIR"
