#!/bin/bash
# ============================================================================
#  run_all.sh — Runs the entire pipeline sequentially (with resume + timing)
#  Usage:
#      ./run_all.sh              # Start from Step 01
#      ./run_all.sh 6            # Resume from Step 06
#      ./run_all.sh pharokka     # Resume from a partial or full script name
# ============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
START_STEP=""

show_help() {
    cat << EOF
Usage: ./run_all.sh [OPTIONS]

Options:
  -i, --input DIR       Path to input FASTQ directory
  -o, --outdir DIR      Output directory (default: pipeline_output)
  -t, --threads INT     CPU threads (default: 8)
  -m, --mem INT         SPAdes RAM in GB (default: 7)
  -f, --from STEP       Start/resume from step number or name (default: 1)
  -h, --help            Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)   export FASTQ_DIR="$2"; shift 2 ;;
        -o|--outdir)  export PROJECT_DIR="$2"; shift 2 ;;
        -t|--threads) export THREADS="$2"; shift 2 ;;
        -m|--mem)     export SPADES_MEM="$2"; shift 2 ;;
        -f|--from)    START_STEP="$2"; shift 2 ;;
        -h|--help)    show_help; exit 0 ;;
        *)
            # Previous style support (e.g., ./run_all.sh 6 ya ./run_all.sh pharokka)
            START_STEP="$1"
            shift
            ;;
    esac
done

cd "$SCRIPT_DIR"

mkdir -p logs
LOGFILE="logs/run_$(date +'%Y%m%d_%H%M%S').log"
exec > >(tee -a "$LOGFILE") 2>&1
echo "Log file: $LOGFILE"

STEPS=(
    "01_fastp.sh"
    "02_fastqc.sh"
    "03_rasusa.sh"
    "04_spades.sh"
    "05_quast.sh"
    "06_checkv_and_select_best.sh"
    "07_extract_final_genomes.sh"
    "08_pharokka.sh"
    "09_phatyp.sh"
    "10_blast_closest_relative.sh"
    "11_skani.sh"
    "12_kraken2.sh"
    "13_taxmyphage.sh"
    "14_therapy_safety.sh"
    "15_final_summary.sh"
)

START_INDEX=0
if [ -n "$START_STEP" ]; then
    ARG="START_STEP"
    if [[ "$ARG" =~ ^[0-9]+$ ]]; then
        START_INDEX=$((10#$ARG - 1))
    else
        FOUND=-1
        for i in "${!STEPS[@]}"; do
            if [[ "${STEPS[$i]}" == "$ARG" || "${STEPS[$i]}" == *"$ARG"* ]]; then
                FOUND=$i
                break
            fi
        done
        START_INDEX=$FOUND
    fi

    if [ "$START_INDEX" -lt 0 ] || [ "$START_INDEX" -ge "${#STEPS[@]}" ]; then
        echo "ERROR: No step matched '$ARG'. Valid steps:" >&2
        for i in "${!STEPS[@]}"; do
            echo "  $((i+1)). ${STEPS[$i]}" >&2
        done
        exit 1
    fi
    echo "Resume mode: starting from '${STEPS[$START_INDEX]}' (Step $((START_INDEX+1)))."
fi

fmt_duration() {
    local secs="$1"
    printf "%dm %02ds" $((secs / 60)) $((secs % 60))
}

PIPELINE_START=$SECONDS
echo "============================================================"
echo " PhageVerse pipeline — starting full run"
echo "============================================================"

for ((i=START_INDEX; i<${#STEPS[@]}; i++)); do
    step="${STEPS[$i]}"
    step_start=$SECONDS
    echo ""
    echo "------------------------------------------------------------"
    echo " Running [$((i+1))/${#STEPS[@]}]: $step"
    echo "------------------------------------------------------------"
    bash "$SCRIPT_DIR/$step"
    echo " Completed $step in $(fmt_duration $((SECONDS - step_start)))"
done

echo ""
echo "============================================================"
echo " Pipeline complete in $(fmt_duration $((SECONDS - PIPELINE_START)))"
echo " Results: pipeline_output/15_summary/master_summary.tsv"
echo "============================================================"
