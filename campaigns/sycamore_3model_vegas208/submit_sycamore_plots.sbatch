#!/usr/bin/env bash
# Regenerate all post-fit diagnostic plots (walker density profiles, effective k, corners) for completed Sycamore runs.
#SBATCH --job-name=grb_plots208
#SBATCH --partition=small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
if [[ -f "$SUBMIT_DIR/campaigns/sycamore_3model_vegas208/tasks.tsv" ]]; then
  REPO_ROOT="$SUBMIT_DIR"
elif [[ -f "$SUBMIT_DIR/tasks.tsv" ]]; then
  REPO_ROOT="$(cd "$SUBMIT_DIR/../.." && pwd)"
else
  echo "ERROR: Could not locate VegasJetFit repo root from $SUBMIT_DIR" >&2
  exit 1
fi

CAMPAIGN_DIR="$REPO_ROOT/campaigns/sycamore_3model_vegas208"
VENV_DIR="${VENV_DIR:-$REPO_ROOT/.venv_sycamore_vegas208}"
RESULTS_ROOT="${RESULTS_ROOT:-$REPO_ROOT/results/sycamore_3model_vegas208}"

mkdir -p "$REPO_ROOT/logs"
cd "$REPO_ROOT"

if [[ -f "$VENV_DIR/bin/activate" ]]; then
  # shellcheck source=/dev/null
  source "$VENV_DIR/bin/activate"
else
  echo "ERROR: Virtualenv not found at $VENV_DIR. Run setup_sycamore_env.sh first." >&2
  exit 1
fi

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1

python -u "$CAMPAIGN_DIR/plot_sycamore_case.py" \
  --all \
  --results-root "$RESULTS_ROOT"
