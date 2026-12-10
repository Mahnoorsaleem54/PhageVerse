#!/usr/bin/env bash
# ============================================================================
#  STEP 11 — skani Closest Relative against INPHARED2 + Species Name & Metadata
# ============================================================================
set -euo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"

PIPE_OUT="${PROJECT_DIR:-${SCRIPT_DIR}/pipeline_output}"
GENOMES_DIR="${FINAL_GENOMES_DIR:-${PIPE_OUT}/07_final_genomes}"
OUT_DIR="${SKANI_DIR:-${PIPE_OUT}/11_skani}"

INPHARED_SKANI_DB="${INPHARED_SKANI_DB:-/mnt/f/inphared/INPHARED2/inphared_skani_db}"
INPHARED_META="${INPHARED_META:-/mnt/f/inphared/INPHARED2/20261206_170856_inphared2_filtered_genomes.tsv}"
THREADS="${THREADS:-8}"

SKANI_BIN=$(command -v skani || echo "$HOME/miniconda3/envs/skani_env/bin/skani")
PY_BIN=$(command -v python3 || echo "$HOME/miniconda3/envs/phage_pipeline/bin/python3")

mkdir -p "$OUT_DIR"
log "STEP 11: Starting skani search against INPHARED2 (with species names)"

FASTAS=("${GENOMES_DIR}"/*_final.fasta)
if [ ${#FASTAS[@]} -eq 0 ]; then
    echo "No *_final.fasta found in ${GENOMES_DIR}"
    exit 0
fi

# 1. Run skani for each sample
for FASTA in "${FASTAS[@]}"; do
    SAMPLE=$(basename "$FASTA" _final.fasta)
    RAW_OUT="${OUT_DIR}/${SAMPLE}_inphared_skani_raw.tsv"

    if [ -s "$RAW_OUT" ]; then
        echo ">> ${SAMPLE}: INPHARED skani output already exists, skipping"
    else
        echo ">> ${SAMPLE}: running skani against INPHARED2..."
        "$SKANI_BIN" search \
            -d "$INPHARED_SKANI_DB" \
            -q "$FASTA" \
            -o "$RAW_OUT" \
            -t "$THREADS" \
            --min-af 15
    fi
done

# 2. Merge with INPHARED2 metadata (Species Name, Host, Taxonomy, CheckV, PhageLeads)
"$PY_BIN" - "$OUT_DIR" "$INPHARED_META" << 'PYEOF'
import sys, os, glob
import pandas as pd

out_dir, meta_fp = sys.argv[1], sys.argv[2]
meta = pd.read_csv(meta_fp, sep="\t", low_memory=False)
acc_col = [c for c in meta.columns if "accession" in c.lower()][0]
meta["_acc"] = meta[acc_col].astype(str).str.split(".").str[0].str.strip()

top_hits = []
for fp in sorted(glob.glob(os.path.join(out_dir, "*_inphared_skani_raw.tsv"))):
    sample = os.path.basename(fp).replace("_inphared_skani_raw.tsv", "")
    if os.path.getsize(fp) == 0:
        continue
    df = pd.read_csv(fp, sep="\t")
    if df.empty:
        continue

    df.insert(0, "Sample", sample)
    df["_acc"] = df["Ref_file"].astype(str).apply(lambda p: os.path.basename(p).split(".")[0])

    merged = df.merge(meta, on="_acc", how="left").drop(columns=["_acc"])
    merged = merged.sort_values(["ANI", "Align_fraction_query"], ascending=[False, False])

    # Save full per-sample table (all hits with species names)
    merged.to_csv(os.path.join(out_dir, f"{sample}_skani_with_taxonomy.tsv"), sep="\t", index=False)

    # Keep top 1 hit for master summary
    top_hits.append(merged.iloc[[0]])

if top_hits:
    combined = pd.concat(top_hits, ignore_index=True)
    combined_fp = os.path.join(out_dir, "Closest_Phages_skani.csv")
    combined.to_csv(combined_fp, index=False)
    print(f"Saved combined top hits with species names -> {combined_fp}")
    cols = [c for c in ["Sample", "ANI", "Align_fraction_query", "Accession", "Description", "Host", "Genus"] if c in combined.columns]
    print(combined[cols].to_string(index=False))
else:
    print("No skani hits found across samples.")
PYEOF

log "STEP 11 done -> ${OUT_DIR}/Closest_Phages_skani.csv"
