#!/bin/bash
# ============================================================================
#  STEP 15 — Combine CheckV, Pharokka, PhaTYP, BLAST, INPHARED2 skani,
#            Kraken2, taxmyphage & Therapy Safety into master_summary.tsv
#            and generate the MultiQC report
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

mkdir -p "$SUMMARY_DIR"
log "STEP 15: Building master summary"

python3 - "$PROJECT_DIR" "$SUMMARY_DIR/master_summary.tsv" << 'PYEOF'
import sys, os
import pandas as pd

project_dir, out_path = sys.argv[1], sys.argv[2]

def try_read(path, **kwargs):
    if os.path.isfile(path) and os.path.getsize(path) > 0:
        try:
            return pd.read_csv(path, **kwargs)
        except Exception as e:
            print(f"WARNING: Could not read {path}: {e}")
    return None

master = None

def merge_in(df, label):
    global master
    if df is None or df.empty:
        print(f"SKIP (not found/empty): {label}")
        return
    if "Sample" not in df.columns:
        print(f"SKIP (no 'Sample' column): {label}")
        return
    df = df.copy()
    df["Sample"] = df["Sample"].astype(str).str.strip()
    if df["Sample"].duplicated().any():
        dups = df["Sample"].duplicated().sum()
        print(f"WARNING: {label} has {dups} duplicate Sample rows; keeping the first row.")
        df = df.drop_duplicates(subset=["Sample"], keep="first")
    df = df.rename(columns=lambda c: c if c == "Sample" else f"{label}__{c}")
    master = df if master is None else master.merge(df, on="Sample", how="outer")
    print(f"Merged: {label} ({len(df)} rows)")

merge_in(try_read(f"{project_dir}/06_checkv/best_contigs.tsv", sep="\t"), "checkv_best_contig")
merge_in(try_read(f"{project_dir}/08_pharokka/combined_pharokka_length_gc_cds_density.tsv", sep="\t"), "pharokka")
merge_in(try_read(f"{project_dir}/09_phatyp/combined_phatyp_predictions.tsv", sep="\t"), "phatyp")
merge_in(try_read(f"{project_dir}/10_blast_closest_relative/Closest_Phages.csv"), "blast")
merge_in(try_read(f"{project_dir}/11_skani/Closest_Phages_skani.csv"), "inphared_skani")
merge_in(try_read(f"{project_dir}/12_kraken2/combined_kraken2_summary.tsv", sep="\t"), "kraken2")
merge_in(try_read(f"{project_dir}/13_taxmyphage/all_samples_taxonomy.tsv", sep="\t"), "taxmyphage")
merge_in(try_read(f"{project_dir}/14_therapy_safety/therapy_safety_summary.tsv", sep="\t"), "therapy_safety")

if master is not None:
    master = master.sort_values("Sample").reset_index(drop=True)
    tmp_path = out_path + ".tmp"
    master.to_csv(tmp_path, sep="\t", index=False)
    os.replace(tmp_path, out_path)
    print(f"\nMaster summary saved to: {out_path} ({len(master)} samples)")
else:
    print("No result files found — please run Steps 06–14 first.")
PYEOF

log "STEP 15 done -> $SUMMARY_DIR/master_summary.tsv"

# --- MultiQC Report inside 15_summary ---
if command -v multiqc >/dev/null 2>&1; then
    SUMMARY_OUT="${SUMMARY_DIR:-${PROJECT_DIR}/15_summary}"
    if [ -s "${SUMMARY_OUT}/master_summary.tsv" ]; then
        {
            echo "# plot_type: 'table'"
            echo "# section_name: 'PhageVerse Summary (Steps 06-14)'"
            echo "# description: 'Combined CheckV, Pharokka, PhaTYP, BLAST, INPHARED skani, Kraken2, taxmyphage & Therapy Safety'"
            cat "${SUMMARY_OUT}/master_summary.tsv"
        } > "${SUMMARY_OUT}/phage_summary_mqc.tsv"
    fi
    MQC_TARGETS=()
    for d in "$PROJECT_DIR"/01_fastp "$PROJECT_DIR"/02_fastqc "$PROJECT_DIR"/05_quast "$PROJECT_DIR"/12_kraken2 "${SUMMARY_OUT}/phage_summary_mqc.tsv"; do
        [ -e "$d" ] && MQC_TARGETS+=("$d")
    done
    multiqc "${MQC_TARGETS[@]}" -o "$SUMMARY_OUT" -n multiqc_report --ignore "*.kraken" --ignore "*.tmp" --force
    log "STEP 15 MultiQC done -> ${SUMMARY_OUT}/multiqc_report.html"
fi
