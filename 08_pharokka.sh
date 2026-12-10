#!/bin/bash
# ============================================================================
#  STEP 08 — Pharokka: phage genome annotation (1 job x 8 threads for 7.6G RAM)
# ============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool pharokka.py "Pharokka annotation"
soft_skip_if_empty "$PHAROKKA_DB" "PHAROKKA_DB is not set in config, skipping Step 08."
mkdir -p "$PHAROKKA_DIR" "$TMPDIR"
log "STEP 08: Starting Pharokka annotation (threads=$THREADS)"

shopt -s nullglob
FASTAS=("$FINAL_GENOMES_DIR"/*_final.fasta)
shopt -u nullglob

if [ ${#FASTAS[@]} -eq 0 ]; then
    echo "ERROR: No final genomes found in $FINAL_GENOMES_DIR. Run 07_extract_final_genomes.sh first." >&2
    exit 1
fi

for fasta in "${FASTAS[@]}"; do
    SAMPLE=$(basename "$fasta" _final.fasta)
    if [[ -s "$PHAROKKA_DIR/$SAMPLE/pharokka_cds_functions.tsv" && -s "$PHAROKKA_DIR/$SAMPLE/pharokka_length_gc_cds_density.tsv" ]]; then
        echo ">> $SAMPLE: already annotated, skipping"
        continue
    fi
    log "Pharokka: $SAMPLE"
    pharokka.py -i "$fasta" -o "$PHAROKKA_DIR/$SAMPLE" -d "$PHAROKKA_DB" -t "$THREADS" -f
done

combine_one() {
    local filename="$1" outfile="$2" tmpfile="${2}.tmp" header_written=false
    : > "$tmpfile"
    for sample_dir in "$PHAROKKA_DIR"/*/; do
        [[ -d "$sample_dir" ]] || continue
        sample=$(basename "$sample_dir")
        f="${sample_dir}${filename}"
        [[ -s "$f" ]] || continue
        if [ "$header_written" = false ]; then
            head -n1 "$f" | awk -v OFS='\t' '{print "Sample", $0}' > "$tmpfile"
            header_written=true
        fi
        tail -n +2 "$f" | awk -v OFS='\t' -v s="$sample" '{print s, $0}' >> "$tmpfile"
    done
    if [ "$header_written" = true ]; then
        mv "$tmpfile" "$outfile"
        echo "Wrote $outfile"
    else
        rm -f "$tmpfile"
        echo "WARN: $filename not found in any sample."
    fi
}

combine_one "pharokka_cds_functions.tsv" "$PHAROKKA_DIR/combined_pharokka_cds_functions.tsv"
combine_one "pharokka_length_gc_cds_density.tsv" "$PHAROKKA_DIR/combined_pharokka_length_gc_cds_density.tsv"

log "STEP 08 done -> $PHAROKKA_DIR"
