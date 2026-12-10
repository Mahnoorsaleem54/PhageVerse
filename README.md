# PhageVerse

**PhageVerse** is an automated, modular 15-step bioinformatics pipeline for end-to-end bacteriophage whole-genome sequencing (WGS) analysis—from raw Illumina paired-end reads to genome assembly, taxonomic assignment, and therapeutic safety screening.

---

## Pipeline Overview

| Step | Script | Tool(s) | Purpose |
| :--- | :--- | :--- | :--- |
| 01 | `01_fastp.sh` | `fastp` | Adapter trimming and read quality filtering |
| 02 | `02_fastqc.sh` | `FastQC` | Post-trimming read quality reports |
| 03 | `03_rasusa.sh` | `Rasusa` | Read subsampling to target coverage depth |
| 04 | `04_spades.sh` | `SPAdes` | *De novo* viral genome assembly |
| 05 | `05_quast.sh` | `QUAST` | Assembly quality metrics |
| 06 | `06_checkv_and_select_best.sh` | `CheckV` | Viral completeness, host contamination & best contig selection |
| 07 | `07_extract_final_genomes.sh` | `SeqKit` / Python | Extraction and renaming of final phage genomes (`*_final.fasta`) |
| 08 | `08_pharokka.sh` | `Pharokka` | Rapid phage gene calling and functional annotation |
| 09 | `09_phatyp.sh` | `PhaTYP` *(optional)* | Lifestyle prediction (virulent vs. temperate) |
| 10 | `10_blast_closest_relative.sh` | `BLASTn` | Closest viral relative identification |
| 11 | `11_skani.sh` | `skani` + INPHARED | Fast average nucleotide identity (ANI) against INPHARED |
| 12 | `12_kraken2.sh` | `Kraken2` | Taxonomic classification and host/contaminant screening |
| 13 | `13_taxmyphage.sh` | `TaxMyPhage` | ICTV-compliant genus and species taxonomy assignment |
| 14 | `14_therapy_safety.sh` | `NCBI AMRFinderPlus` + `Pharokka` | Screening for AMR, virulence/toxin, stress, and lysogeny genes |
| 15 | `15_final_summary.sh` | Python + `MultiQC` | Consolidated `master_summary.tsv` and interactive HTML report |

---

## Installation

### Option 1: Local Conda/Mamba Setup (GitHub)
```bash
git clone [https://github.com/Mahnoorsaleem54/PhageVerse.git](https://github.com/Mahnoorsaleem54/PhageVerse.git)
cd PhageVerse
chmod +x install_env.sh
./install_env.sh
conda activate phageverse
phageverse --help
```

### Option 2: Docker / Singularity (Recommended for HPC & Reproducibility)
```bash
# Docker
docker pull mahnoorsaleem54/phageverse:1.0.0
docker run --rm mahnoorsaleem54/phageverse:1.0.0 --help

# Singularity / Apptainer (HPC clusters)
singularity pull docker://mahnoorsaleem54/phageverse:1.0.0
singularity run phageverse_1.0.0.sif --help
```

---

## Database Configuration

Before running PhageVerse for the first time, configure the local paths for your reference databases in `00_config.sh`:
- `CHECKV_DB`
- `PHAROKKA_DB`
- `KRAKEN2_DB`
- `BLAST_VIRAL_DB`
- `SKANI_DB` / `INPHARED_DIR`

*(Note: The NCBI AMRFinderPlus database is downloaded automatically during `install_env.sh` via `amrfinder -u`, and `TaxMyPhage` auto-installs its database on first run if missing.)*

---

## Usage

Run the complete pipeline on a folder of paired-end FASTQ files (`*_R1*.fastq.gz`, `*_R2*.fastq.gz`):
```bash
phageverse -i /path/to/fastq_dir -o /path/to/results
```

Resume from a specific step (e.g., Step 14):
```bash
phageverse -i /path/to/fastq_dir -o /path/to/results --from 14
```

### Key Output Files
- `07_final_genomes/*_final.fasta` — Curated final phage genome assemblies
- `14_therapy_safety/therapy_safety_summary.tsv` — Per-phage AMR, virulence, stress, and lysogeny screening table (`PASS` / `REVIEW`)
- `15_summary/master_summary.tsv` — Unified table combining CheckV, Pharokka, PhaTYP, BLAST, skani, Kraken2, TaxMyPhage, and therapy safety results
- `15_summary/multiqc_report.html` — Interactive MultiQC summary report
