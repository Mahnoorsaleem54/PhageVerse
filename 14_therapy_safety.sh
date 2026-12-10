#!/usr/bin/env bash
# ============================================================================
#  STEP 14 — Phage Therapy Safety Screening
#    1) NCBI AMRFinderPlus (--plus: AMR, Virulence/Toxins & Stress genes)
#    2) Pharokka Lysogeny Gene Flagging (integrase/recombinase/transposase/excisionase)
# ============================================================================
set -euo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"

PIPE_OUT="${PROJECT_DIR:-${SCRIPT_DIR}/pipeline_output}"
GENOMES_DIR="${FINAL_GENOMES_DIR:-${PIPE_OUT}/07_final_genomes}"
PHAROKKA_DIR="${PHAROKKA_DIR:-${PIPE_OUT}/08_pharokka}"
OUT_DIR="${SAFETY_DIR:-${PIPE_OUT}/14_therapy_safety}"
# AMRFinderPlus uses fractions (0.0 to 1.0) for identity and coverage
MINID="${AMRFINDER_MINID:-0.80}"
MINCOV="${AMRFINDER_MINCOV:-0.60}"
THREADS="${THREADS:-8}"

mkdir -p "$OUT_DIR"
log "STEP 14: Phage therapy safety screening (NCBI AMRFinderPlus + Lysogeny check)"

FASTAS=("${GENOMES_DIR}"/*_final.fasta)
if [ ${#FASTAS[@]} -eq 0 ]; then
    echo "No *_final.fasta found in ${GENOMES_DIR}"
    exit 0
fi

# 1. Run NCBI AMRFinderPlus (--plus) on each genome
if command -v amrfinder >/dev/null 2>&1; then
    for FASTA in "${FASTAS[@]}"; do
        SAMPLE=$(basename "$FASTA" _final.fasta)
        AMR_OUT="${OUT_DIR}/${SAMPLE}_amrfinder.tsv"

        if [ ! -s "$AMR_OUT" ]; then
            amrfinder \
                --nucleotide "$FASTA" \
                --plus \
                --ident_min "$MINID" \
                --coverage_min "$MINCOV" \
                --threads "$THREADS" \
                --output "$AMR_OUT"
        fi
    done
else
    echo "[WARN] amrfinder not found in PATH. Skipping AMR/Virulence scan."
fi

# 2. Combine AMRFinderPlus hits + Pharokka lysogeny gene flags into one summary TSV
python3 - "$GENOMES_DIR" "$PHAROKKA_DIR" "$OUT_DIR" << 'PYEOF'
import sys, os, glob, re
import pandas as pd

genomes_dir, pharokka_dir, out_dir = sys.argv[1:4]
LYSOGENY_PATTERN = re.compile(r"\b(integrase|recombinase|transposase|excisionase)\b", re.IGNORECASE)

def parse_amrfinder(fp):
    amr_genes, vir_genes, stress_genes = [], [], []
    if not os.path.isfile(fp) or os.path.getsize(fp) == 0:
        return amr_genes, vir_genes, stress_genes
    df = pd.read_csv(fp, sep="\t")
    if df.empty:
        return amr_genes, vir_genes, stress_genes

    gene_col = next((c for c in ["Element symbol", "Gene symbol"] if c in df.columns), None)
    type_col = next((c for c in ["Element type", "Type"] if c in df.columns), None)
    if gene_col is None or type_col is None:
        return amr_genes, vir_genes, stress_genes

    for _, row in df.iterrows():
        gene = str(row[gene_col]).strip()
        etype = str(row[type_col]).strip().upper()
        if not gene or gene.lower() == "nan":
            continue
        if etype == "AMR":
            amr_genes.append(gene)
        elif etype == "VIRULENCE":
            vir_genes.append(gene)
        elif etype == "STRESS":
            stress_genes.append(gene)

    return sorted(set(amr_genes)), sorted(set(vir_genes)), sorted(set(stress_genes))

def scan_pharokka_lysogeny(sample_dir):
    fp = os.path.join(sample_dir, "pharokka_cds_final_merged_output.tsv")
    if not os.path.isfile(fp) or os.path.getsize(fp) == 0:
        return None
    df = pd.read_csv(fp, sep="\t", low_memory=False)
    col = next((c for c in ["annot", "product", "Description"] if c in df.columns), None)
    if col is None:
        return []
    hits = []
    for val in df[col].dropna().astype(str):
        if LYSOGENY_PATTERN.search(val):
            hits.append(val.strip())
    return sorted(set(hits))

rows = []
for fasta in sorted(glob.glob(os.path.join(genomes_dir, "*_final.fasta"))):
    sample = os.path.basename(fasta).replace("_final.fasta", "")

    amr_genes, vir_genes, stress_genes = parse_amrfinder(os.path.join(out_dir, f"{sample}_amrfinder.tsv"))
    lyso_genes = scan_pharokka_lysogeny(os.path.join(pharokka_dir, sample))

    lyso_count = len(lyso_genes) if lyso_genes is not None else -1
    lyso_str = "; ".join(lyso_genes) if lyso_genes else ("None" if lyso_genes is not None else "Pharokka_missing")

    if len(amr_genes) == 0 and len(vir_genes) == 0 and lyso_count == 0:
        flag = "PASS"
    elif lyso_count == -1:
        flag = "CHECK_PHAROKKA"
    else:
        flag = "REVIEW"

    rows.append({
        "Sample": sample,
        "AMR_Count": len(amr_genes),
        "AMR_Genes": "; ".join(amr_genes) if amr_genes else "None",
        "Virulence_Count": len(vir_genes),
        "Virulence_Genes": "; ".join(vir_genes) if vir_genes else "None",
        "Stress_Count": len(stress_genes),
        "Stress_Genes": "; ".join(stress_genes) if stress_genes else "None",
        "Lysogeny_Gene_Count": lyso_count,
        "Lysogeny_Genes_Pharokka": lyso_str,
        "Therapy_Safety_Flag": flag,
    })

out_fp = os.path.join(out_dir, "therapy_safety_summary.tsv")
res_df = pd.DataFrame(rows)
res_df.to_csv(out_fp, sep="\t", index=False)
print(res_df.to_string(index=False))
print(f"\nSaved -> {out_fp}")
PYEOF

log "STEP 14 done -> ${OUT_DIR}/therapy_safety_summary.tsv"