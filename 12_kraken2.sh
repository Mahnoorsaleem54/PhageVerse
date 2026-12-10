#!/bin/bash
# ============================================================================
#  STEP 12 — Kraken2: Taxonomic / contamination check (unified & taxID-fixed)
#  KRAKEN_MODE="genomes" (default): classifies 07_final_genomes/*_final.fasta
#  KRAKEN_MODE="reads"            : classifies trimmed FASTQ reads
#  KRAKEN_MMAP="1" (default)      : uses --memory-mapping (safe for 7.6G RAM)
# ============================================================================
set -Eeuo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

need_tool kraken2 "Kraken2"
export TMPDIR="${TMP_DIR:-$PROJECT_DIR/_tmp}"
mkdir -p "$KRAKEN_DIR" "$TMPDIR"

KRAKEN_MODE="${KRAKEN_MODE:-genomes}"
KRAKEN_MMAP="${KRAKEN_MMAP:-1}"

if [[ -z "${KRAKEN2_DB:-}" || ! -d "$KRAKEN2_DB" ]]; then
    echo "ERROR: KRAKEN2_DB directory not found: '${KRAKEN2_DB:-}'" >&2
    exit 1
fi
for db_file in hash.k2d opts.k2d taxo.k2d; do
    if [[ ! -s "$KRAKEN2_DB/$db_file" ]]; then
        echo "ERROR: Database file is missing or empty: $KRAKEN2_DB/$db_file" >&2
        exit 1
    fi
done

log "STEP 12: Starting Kraken2 (mode=$KRAKEN_MODE, mmap=$KRAKEN_MMAP, threads=${THREADS:-8})"

MMAP_FLAG=()
if [[ "$KRAKEN_MMAP" == "1" ]]; then
    MMAP_FLAG+=(--memory-mapping)
fi

if [[ "$KRAKEN_MODE" == "genomes" ]]; then
    shopt -s nullglob
    FASTAS=("$FINAL_GENOMES_DIR"/*_final.fasta)
    shopt -u nullglob

    if [[ ${#FASTAS[@]} -eq 0 ]]; then
        echo "ERROR: No *_final.fasta files found in $FINAL_GENOMES_DIR." >&2
        exit 1
    fi

    for fasta in "${FASTAS[@]}"; do
        [[ -s "$fasta" ]] || { echo "ERROR: Empty FASTA: $fasta" >&2; exit 1; }
        grep -q '^>' "$fasta" || { echo "ERROR: FASTA header missing: $fasta" >&2; exit 1; }

        SAMPLE="$(basename "$fasta" _final.fasta)"
        REPORT="$KRAKEN_DIR/${SAMPLE}.report"
        OUTPUT="$KRAKEN_DIR/${SAMPLE}.kraken"
        LOGFILE="$KRAKEN_DIR/${SAMPLE}.kraken2.log"

        if [[ -s "$REPORT" && -s "$OUTPUT" ]]; then
            echo ">> $SAMPLE: valid outputs already exist, skipping"
            continue
        fi

        rm -f "$REPORT" "$OUTPUT" "$REPORT.tmp" "$OUTPUT.tmp"
        log "Kraken2 (genome): $SAMPLE"

        if kraken2 \
            --db "$KRAKEN2_DB" \
            --threads "${THREADS:-8}" \
            "${MMAP_FLAG[@]}" \
            --report "$REPORT.tmp" \
            --output "$OUTPUT.tmp" \
            "$fasta" > "$LOGFILE" 2>&1; then
            [[ -s "$REPORT.tmp" && -s "$OUTPUT.tmp" ]] || {
                echo "ERROR: Kraken2 output is empty for $SAMPLE ($LOGFILE)" >&2
                rm -f "$REPORT.tmp" "$OUTPUT.tmp"
                exit 1
            }
            mv "$REPORT.tmp" "$REPORT"
            mv "$OUTPUT.tmp" "$OUTPUT"
            echo ">> $SAMPLE complete"
        else
            status=$?
            echo "ERROR: Kraken2 failed on $SAMPLE (exit $status). Log: $LOGFILE" >&2
            rm -f "$REPORT.tmp" "$OUTPUT.tmp"
            exit "$status"
        fi
    done

elif [[ "$KRAKEN_MODE" == "reads" ]]; then
    READS_DIR=""
    for cand in "${FASTP_DIR:-}" "${TRIM_DIR:-}" "${TRIMMED_DIR:-}" "${CLEAN_DIR:-}" \
                "$PROJECT_DIR/01_fastp" "$PROJECT_DIR/02_fastp" \
                "$PROJECT_DIR/01_trimmed" "$PROJECT_DIR/02_trimmed" \
                "${RAW_READS_DIR:-}" "${RAW_DIR:-}"; do
        if [[ -n "$cand" && -d "$cand" ]]; then
            if compgen -G "$cand/*.fastq*" >/dev/null || compgen -G "$cand/*.fq*" >/dev/null; then
                READS_DIR="$cand"
                break
            fi
        fi
    done
    [[ -n "$READS_DIR" ]] || { echo "ERROR: Reads directory not found." >&2; exit 1; }
    echo "Using reads from: $READS_DIR"

    shopt -s nullglob
    ALL_FASTQS=("$READS_DIR"/*.fastq.gz "$READS_DIR"/*.fq.gz "$READS_DIR"/*.fastq "$READS_DIR"/*.fq)
    shopt -u nullglob

    FOUND_ANY=0
    for R1 in "${ALL_FASTQS[@]}"; do
        FNAME=$(basename "$R1")
        if [[ "$FNAME" =~ ^(.+)(_clean|_trimmed|_fastp)?(_R1_001|_R1|_1)(\.trimmed|\.trim|_trim|\.clean|_trimmed|_clean)?(\.fastq\.gz|\.fq\.gz|\.fastq|\.fq)$ ]]; then
            SAMPLE="${BASH_REMATCH[1]}"
            MID1="${BASH_REMATCH[2]}"
            R1_TAG="${BASH_REMATCH[3]}"
            MID2="${BASH_REMATCH[4]}"
            EXT="${BASH_REMATCH[5]}"
            R2_TAG="${R1_TAG/1/2}"
            R2="$(dirname "$R1")/${SAMPLE}${MID1}${R2_TAG}${MID2}${EXT}"
        else
            continue
        fi

        FOUND_ANY=1
        REPORT="$KRAKEN_DIR/${SAMPLE}.report"
        OUTPUT="$KRAKEN_DIR/${SAMPLE}.kraken"
        LOGFILE="$KRAKEN_DIR/${SAMPLE}.kraken2.log"

        if [[ -s "$REPORT" ]]; then
            echo ">> $SAMPLE: already classified, skipping"
            continue
        fi

        rm -f "$REPORT.tmp" "$OUTPUT.tmp"
        log "Kraken2 (reads): $SAMPLE"

        KRAKEN_ARGS=(
            --db "$KRAKEN2_DB"
            --threads "${THREADS:-8}"
            "${MMAP_FLAG[@]}"
            --report "$REPORT.tmp"
            --output "$OUTPUT.tmp"
        )
        [[ "$EXT" == *.gz ]] && KRAKEN_ARGS+=(--gzip-compressed)
        if [[ -f "$R2" ]]; then
            KRAKEN_ARGS+=(--paired "$R1" "$R2")
        else
            KRAKEN_ARGS+=("$R1")
        fi

        if kraken2 "${KRAKEN_ARGS[@]}" > "$LOGFILE" 2>&1; then
            mv "$REPORT.tmp" "$REPORT"
            mv "$OUTPUT.tmp" "$OUTPUT"
            # Large per-read .kraken files are not needed by MultiQC/Step 15; remove unless explicitly kept
            if [[ "${KEEP_KRAKEN_READ_OUTPUT:-0}" == "0" ]]; then
                rm -f "$OUTPUT"
            fi
            echo ">> $SAMPLE complete"
        else
            status=$?
            echo "ERROR: Kraken2 failed on $SAMPLE (exit $status). Log: $LOGFILE" >&2
            rm -f "$REPORT.tmp" "$OUTPUT.tmp"
            exit "$status"
        fi
    done
    [[ "$FOUND_ANY" -eq 1 ]] || { echo "ERROR: No R1 FASTQ files found in $READS_DIR." >&2; exit 1; }
else
    echo "ERROR: Invalid KRAKEN_MODE='$KRAKEN_MODE' (use 'genomes' or 'reads')." >&2
    exit 1
fi

# Combined summary using stable NCBI taxIDs (10239=Viruses, 2=Bacteria)
python3 - "$KRAKEN_DIR" <<'PYTHON'
import os, sys, glob, csv

report_dir = sys.argv[1]
out_path = os.path.join(report_dir, "combined_kraken2_summary.tsv")
temp_path = out_path + ".tmp"

reports = sorted(
    p for p in glob.glob(os.path.join(report_dir, "*.report"))
    if not p.endswith(".tmp")
)

rows = []
for path in reports:
    sample = os.path.basename(path)[:-len(".report")]
    unclassified = virus = bacteria = 0.0
    valid_report = False

    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 6:
                continue
            try:
                pct = float(parts[0].strip())
            except ValueError:
                continue
            rank = parts[3].strip()
            taxid = parts[4].strip()
            valid_report = True
            if rank == "U":
                unclassified = pct
            elif taxid == "10239":
                virus = pct
            elif taxid == "2":
                bacteria = pct

    if not valid_report:
        raise SystemExit(f"ERROR: Report for {sample} is empty or invalid: {path}")

    rows.append({
        "Sample": sample,
        "Unclassified (%)": round(unclassified, 4),
        "Classified-Virus (%)": round(virus, 4),
        "Bacteria (%)": round(bacteria, 4),
    })

if not rows:
    raise SystemExit("ERROR: No valid Kraken2 .report files found.")

fieldnames = ["Sample", "Unclassified (%)", "Classified-Virus (%)", "Bacteria (%)"]
with open(temp_path, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

os.replace(temp_path, out_path)
print(f"Summary generated: {out_path} ({len(rows)} samples)")
PYTHON

log "STEP 12 done -> $KRAKEN_DIR"
