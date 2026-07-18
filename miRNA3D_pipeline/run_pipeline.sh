#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — convenience entry point for the miRNA3D pipeline.
#
# Wraps Snakemake so the whole pipeline (stages 01-06) can be launched with a
# single command, with sensible defaults and pre-flight checks for Rosetta
# and PyMOL. All actual configuration (paths, decoy counts, colors, ...)
# lives in config.yaml — this script only controls *how* the run is invoked.
#
# Usage:
#   ./run_pipeline.sh                 # run the full pipeline, all cores
#   ./run_pipeline.sh --cores 8       # limit parallelism
#   ./run_pipeline.sh --dry-run       # show the Snakemake DAG without running
#   ./run_pipeline.sh --target results/reports
#   ./run_pipeline.sh --config my_config.yaml
# =============================================================================
set -euo pipefail

CORES="all"
CONFIG_FILE="config.yaml"
TARGET=""
DRY_RUN=false
FORCE=false

usage() {
    grep '^#' "$0" | sed -n '2,20p' | sed 's/^# \{0,1\}//'
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --cores)
            CORES="$2"; shift 2 ;;
        --config)
            CONFIG_FILE="$2"; shift 2 ;;
        --target)
            TARGET="$2"; shift 2 ;;
        --dry-run|-n)
            DRY_RUN=true; shift ;;
        --forceall)
            FORCE=true; shift ;;
        -h|--help)
            usage ;;
        *)
            echo "Unknown argument: $1" >&2
            usage ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

if ! command -v snakemake >/dev/null 2>&1; then
    echo "[ERROR] snakemake not found on PATH. Install the conda environment first:" >&2
    echo "        conda env create -f environment.yml && conda activate mirna3d" >&2
    exit 1
fi

if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "[ERROR] Config file not found: $CONFIG_FILE" >&2
    exit 1
fi

echo "=============================================================="
echo " miRNA3D_pipeline"
echo " Config : $CONFIG_FILE"
echo " Cores  : $CORES"
echo "=============================================================="

if ! command -v rna_denovo.default.macosclangrelease >/dev/null 2>&1 && \
   ! command -v rna_denovo.default.linuxgccrelease >/dev/null 2>&1 && \
   [[ -z "${ROSETTA3_BIN:-}" ]]; then
    echo "[WARN] No rna_denovo executable found on PATH and \$ROSETTA3_BIN is unset."
    echo "       Stage 02 will fall back to --dry-run (commands generated, not executed)."
    echo "       See README.md 'Rosetta installation' for setup instructions."
fi

if ! command -v pymol >/dev/null 2>&1; then
    echo "[WARN] pymol not found on PATH. Stage 05 (rendering) will fail until it is installed."
    echo "       conda install -c conda-forge -c schrodinger pymol-open-source"
fi

SNAKE_ARGS=(--cores "$CORES" --configfile "$CONFIG_FILE" --printshellcmds --reason)
$DRY_RUN && SNAKE_ARGS+=(--dry-run)
$FORCE && SNAKE_ARGS+=(--forceall)
[[ -n "$TARGET" ]] && SNAKE_ARGS+=("$TARGET")

echo "+ snakemake ${SNAKE_ARGS[*]}"
exec snakemake "${SNAKE_ARGS[@]}"
