#!/usr/bin/env bash
# Regenerate all post-fit diagnostic plots for completed free-q spheroidal wall runs on Sycamore lowpri.
#SBATCH --job-name=grb_fq_plots
#SBATCH --partition=lowpri
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
if [[ -f "$SUBMIT_DIR/campaigns/sycamore_free_q_vegas208/tasks.tsv" ]]; then
  REPO_ROOT="$SUBMIT_DIR"
elif [[ -f "$SUBMIT_DIR/tasks.tsv" ]]; then
  REPO_ROOT="$(cd "$SUBMIT_DIR/../.." && pwd)"
else
  echo "ERROR: Could not locate VegasJetFit repo root from $SUBMIT_DIR" >&2
  exit 1
fi

CAMPAIGN_DIR="$REPO_ROOT/campaigns/sycamore_free_q_vegas208"
PLOTTER="$REPO_ROOT/campaigns/sycamore_3model_vegas208/plot_sycamore_case.py"
VENV_DIR="${VENV_DIR:-$REPO_ROOT/.venv_sycamore_vegas208}"
RESULTS_ROOT="${RESULTS_ROOT:-$REPO_ROOT/results/sycamore_3model_vegas208}"

mkdir -p "$REPO_ROOT/logs"
cd "$REPO_ROOT"

if [[ -f "$VENV_DIR/bin/activate" ]]; then
  # shellcheck source=/dev/null
  source "$VENV_DIR/bin/activate"
else
  echo "ERROR: Virtualenv not found at $VENV_DIR. Run campaigns/sycamore_3model_vegas208/setup_sycamore_env.sh first." >&2
  exit 1
fi

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1

python -u "$PLOTTER" \
  --all \
  --tasks-tsv "$CAMPAIGN_DIR/tasks.tsv" \
  --results-root "$RESULTS_ROOT"
