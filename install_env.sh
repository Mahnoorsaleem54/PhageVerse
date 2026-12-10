#!/bin/bash
# ============================================================================
#  install_env.sh — Creates a single conda environment containing ALL core
#  pipeline tools (fastp, fastqc, rasusa, spades, quast, checkv, seqkit,
#  samtools, pharokka, kraken2, taxmyphage, blast, skani, multiqc, pandas,
#  biopython).
#
#  Run this script ONLY ONCE. Afterwards, simply run:
#     conda activate phage_pipeline
#     ./run_all.sh
#  No need to switch environments between pipeline steps.
#
#  Requirement: conda or mamba must already be installed (Miniconda/Miniforge).
#  If mamba is available, it will be used for faster solving; otherwise conda
#  will be used.
# ============================================================================
set -euo pipefail

ENV_NAME="phageverse"
PY_VER="3.10"
INSTALL_ABRICATE=true
INSTALL_CLI=true
CLI_NAME="phageverse"
show_help() {
	cat <<EOF

Usage: ./install_env.sh [OPTIONS]

Options:
-n, --env-name NAME     Main conda environment name (default: phage_pipeline)
--skip-abricate 		Skip installing separate abricate_env
--no-cli 				Do not register global '${CLI_NAME}' command
-h, --help				Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -n|--env-name)   ENV_NAME="$2"; shift 2 ;;
        --skip-abricate) INSTALL_ABRICATE=false; shift ;;
        --no-cli)        INSTALL_CLI=false; shift ;;
        -h|--help)       show_help; exit 0 ;;
        *)
            # Purana style support (e.g., ./install_env.sh my_custom_env)
            ENV_NAME="$1"
            shift
            ;;
    esac
done

if command -v mamba >/dev/null 2>&1; then
    SOLVER="mamba"
elif command -v conda >/dev/null 2>&1; then
    SOLVER="conda"
else
    echo "ERROR: Neither conda nor mamba was found. Please install Miniconda or Miniforge first:"
    echo "  https://github.com/conda-forge/miniforge"
    exit 1
fi

echo ">>> Solver: $SOLVER"
echo ">>> Environment name: $ENV_NAME"

# ----------------------------------------------------------------------------
# If the environment already exists, do not recreate it; just install/update
# any missing packages inside it.
# ----------------------------------------------------------------------------
if $SOLVER env list | grep -qE "^\s*${ENV_NAME}\s"; then
    echo ">>> '$ENV_NAME' already exists — installing/updating packages in place."
    CREATE_OR_UPDATE="install"
else
    echo ">>> Creating new environment '$ENV_NAME'..."
    CREATE_OR_UPDATE="create"
fi

# ----------------------------------------------------------------------------
# Step 1: Install all core bioinformatics tools from conda-forge + bioconda
# WITHOUT rigid numpy/pandas version pins (avoids solver conflicts across
# different machines/mirrors and solves cleanly on Python 3.10).
#
# NOTE: PhaTYP (Step 09, optional) is NOT included in this list — it is a
# deep-learning repository that requires older pinned PyTorch/transformers
# versions that cannot reliably co-solve with spades/pharokka/checkv.
#   - If you do NOT need PhaTYP -> this script is sufficient; everything runs
#     in this single environment.
#   - If you need PhaTYP -> set up a separate phatyp_env for Step 09 only.
#     All other pipeline steps run inside "$ENV_NAME".
# ----------------------------------------------------------------------------
$SOLVER "$CREATE_OR_UPDATE" -y -n "$ENV_NAME" \
    --override-channels -c conda-forge -c bioconda \
    "python=${PY_VER}" \
    fastp \
    fastqc \
    rasusa \
    spades \
    quast \
    checkv \
    seqkit \
    samtools \
    pharokka \
    kraken2 \
    blast \
    skani \
	ncbi-amrfinderplus \
	multiqc \
    prodigal \
    pandas \
    biopython \
    pyarrow

echo ""
echo ">>> Step 2: Installing taxmyphage via pip inside '$ENV_NAME'..."
# Install taxmyphage without upgrading already-installed conda packages
$SOLVER run -n "$ENV_NAME" pip install --upgrade-strategy only-if-needed taxmyphage

echo ""
echo ">>> Step 3: Checking numpy/pandas ABI compatibility..."
if ! $SOLVER run -n "$ENV_NAME" python -c "import numpy, pandas; print('OK -> numpy:', numpy.__version__, '| pandas:', pandas.__version__)" 2>/dev/null; then
    echo ">>> Fixing numpy/pandas ABI mismatch via conda-forge..."
    $SOLVER install -y -n "$ENV_NAME" --override-channels -c conda-forge --force-reinstall numpy pandas
    $SOLVER run -n "$ENV_NAME" python -c "import numpy, pandas; print('Fixed -> numpy:', numpy.__version__, '| pandas:', pandas.__version__)"
fi

echo ""
echo ">>> Step 4: Downloading NCBI AMRFinderPlus database..."
$SOLVER run -n "$ENV_NAME" amrfinder -u

echo ""
if [ "$INSTALL_CLI" = true ]; then
    echo ">>> Step 5: Registering global '${CLI_NAME}' CLI command..."
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    CONDA_BASE="$(conda info --base 2>/dev/null || $SOLVER info --base | tail -n 1)"
    chmod +x "$SCRIPT_DIR/run_all.sh"
    ln -sf "$SCRIPT_DIR/run_all.sh" "$CONDA_BASE/envs/$ENV_NAME/bin/$CLI_NAME"
    echo ">>> Registered: $CLI_NAME -> $SCRIPT_DIR/run_all.sh"
fi
echo "============================================================"
echo " DONE. Now simply run:"
echo ""
echo "   conda activate $ENV_NAME"
echo "   ./run_all.sh"
echo "   phageverse --help   (or ./run_all.sh --help)"
echo ""
echo " Database paths (CHECKV_DB, PHAROKKA_DB, KRAKEN2_DB, BLAST_VIRAL_DB,"
echo " SKANI_DB, INPHARED_DIR) still need to be configured ONCE in 00_config.sh."
echo ""
echo " Before running taxmyphage for the first time, its reference database"
echo " must be downloaded (Step 13 will auto-run 'taxmyphage install' if missing)."
echo "============================================================"
