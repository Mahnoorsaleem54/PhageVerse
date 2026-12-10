#!/bin/bash
# ============================================================================
#  STEP 10 — BLASTN: Single-pass batched search for closest viral RefSeq phage
#  Loads BLAST DB ONCE for all pending samples, splits back per-sample TSVs,
#  and builds Closest_Phages.csv. Fully resume-safe.
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool blastn "BLAST closest relative"
soft_skip_if_empty "${BLAST_VIRAL_DB:-}" "BLAST_VIRAL_DB is not set in config, skipping Step 10."

export TMPDIR="${TMP_DIR:-$PROJECT_DIR/_tmp}"
mkdir -p "$BLAST_DIR" "$TMPDIR"
log "STEP 10: Starting batched BLAST closest relative search"

shopt -s nullglob
FASTAS=("$FINAL_GENOMES_DIR"/*_final.fasta)
shopt -u nullglob

if [[ ${#FASTAS[@]} -eq 0 ]]; then
    echo "ERROR: No final genomes found in $FINAL_GENOMES_DIR." >&2
    exit 1
fi

BATCH_FASTA="$TMPDIR/blast_batch_$$.fasta"
BATCH_OUT="$TMPDIR/blast_batch_$$.tsv"
trap 'rm -f "$BATCH_FASTA" "$BATCH_OUT"' EXIT

PENDING_SAMPLES=()
: > "$BATCH_FASTA"

for fasta in "${FASTAS[@]}"; do
    SAMPLE=$(basename "$fasta" _final.fasta)
    # Resume-safe: .tsv exists (even 0-byte for verified "No hit") -> skip
    if [[ -f "$BLAST_DIR/${SAMPLE}.tsv" ]]; then
        echo ">> $SAMPLE: BLAST output already exists, skipping"
        continue
    fi
    PENDING_SAMPLES+=("$SAMPLE")
    awk -v s="$SAMPLE" '/^>/ {print ">" s "|||" substr($0, 2); next} {print}' "$fasta" >> "$BATCH_FASTA"
done

if [[ ${#PENDING_SAMPLES[@]} -gt 0 ]]; then
    log "Running single batched blastn for ${#PENDING_SAMPLES[@]} samples (threads=${THREADS:-8})"
    blastn -query "$BATCH_FASTA" -db "$BLAST_VIRAL_DB" \
        -out "$BATCH_OUT" \
        -outfmt "6 qseqid sseqid stitle pident qcovs length evalue bitscore" \
        -max_target_seqs 1 -max_hsps 1 -num_threads "${THREADS:-8}"

    # Split batched output into per-sample TSVs atomically
    python3 - "$BATCH_OUT" "$BLAST_DIR" "${PENDING_SAMPLES[@]}" << 'EOF'
import os, sys
from collections import defaultdict

batch_out = sys.argv[1]
blast_dir = sys.argv[2]
pending = sys.argv[3:]

per_sample = defaultdict(list)
if os.path.isfile(batch_out):
    with open(batch_out, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            qseqid = parts[0]
            if "|||" in qseqid:
                sample, orig_q = qseqid.split("|||", 1)
                parts[0] = orig_q
                per_sample[sample].append("\t".join(parts))

for sample in pending:
    tmp_path = os.path.join(blast_dir, f"{sample}.tsv.tmp")
    final_path = os.path.join(blast_dir, f"{sample}.tsv")
    with open(tmp_path, "w", encoding="utf-8") as out:
        for row in per_sample.get(sample, []):
            out.write(row + "\n")
    os.replace(tmp_path, final_path)
EOF
fi

python3 - "$BLAST_DIR" << 'EOF'
import sys, glob, os
import pandas as pd

blast_dir = sys.argv[1]
rows = []
for file in sorted(glob.glob(os.path.join(blast_dir, "*.tsv"))):
    if file.endswith(".tmp"):
        continue
    sample = os.path.basename(file)[:-4]
    if os.path.getsize(file) == 0:
        rows.append([sample, "No hit", "", "", "", "", "", ""])
        continue
    df = pd.read_csv(file, sep="\t", header=None)
    # Sort by bitscore descending so multi-contig samples still pick top hit
    df = df.sort_values(by=7, ascending=False)
    top = df.iloc[0]
    rows.append([sample, top[0], top[1], top[2], top[3], top[4], top[5], top[7]])

summary = pd.DataFrame(rows, columns=[
    "Sample", "Query", "Accession", "Closest_Phage",
    "Identity", "Coverage", "Alignment_Length", "Bitscore"
])
out = os.path.join(blast_dir, "Closest_Phages.csv")
tmp = out + ".tmp"
summary.to_csv(tmp, index=False)
os.replace(tmp, out)
print(summary.to_string(index=False))
print(f"\nSaved to: {out}")
EOF

log "STEP 10 done -> $BLAST_DIR/Closest_Phages.csv"
