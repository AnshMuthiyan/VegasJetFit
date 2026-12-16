#!/usr/bin/env bash
# Submit all 10 log-space free-q spheroidal wall MCMC fits (10 bursts, log10(q) in [-1, 1], s=4 fixed, 100 cores each) on UNC Sycamore lowpri.
#SBATCH --job-name=grb_fqlog208
#SBATCH --partition=lowpri
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=100
#SBATCH --mem=240G
#SBATCH --time=5-00:00:00
#SBATCH --array=0-9
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
if [[ -f "$SUBMIT_DIR/campaigns/sycamore_free_q_log_vegas208/tasks.tsv" ]]; then
  REPO_ROOT="$SUBMIT_DIR"
elif [[ -f "$SUBMIT_DIR/tasks.tsv" ]]; then
  REPO_ROOT="$(cd "$SUBMIT_DIR/../.." && pwd)"
else
  echo "ERROR: Could not locate VegasJetFit repo root from $SUBMIT_DIR" >&2
  exit 1
fi

CAMPAIGN_DIR="$REPO_ROOT/campaigns/sycamore_free_q_log_vegas208"
RUNNER="$REPO_ROOT/campaigns/sycamore_3model_vegas208/run_sycamore_case.py"
VENV_DIR="${VENV_DIR:-$REPO_ROOT/.venv_sycamore_vegas208}"
RESULTS_ROOT="${RESULTS_ROOT:-$REPO_ROOT/results/sycamore_3model_vegas208}"

mkdir -p "$REPO_ROOT/logs" "$RESULTS_ROOT"
cd "$REPO_ROOT"

if [[ -f "$VENV_DIR/bin/activate" ]]; then
  # shellcheck source=/dev/null
  source "$VENV_DIR/bin/activate"
else
  echo "ERROR: Virtualenv not found at $VENV_DIR. Run campaigns/sycamore_3model_vegas208/setup_sycamore_env.sh first." >&2
  exit 1
fi

# Pin BLAS/OpenMP to 1 thread inside each of the 100 multiprocessing worker processes.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1

TASK_LINE="$(awk -F'\t' -v id="$SLURM_ARRAY_TASK_ID" 'NR>1 && $1==id {print $2 "\t" $3 "\t" $4}' "$CAMPAIGN_DIR/tasks.tsv")"
if [[ -z "$TASK_LINE" ]]; then
  echo "ERROR: No task entry for SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID" >&2
  exit 1
fi
IFS=$'\t' read -r EVENT VARIANT REL_CASE_DIR <<< "$TASK_LINE"

echo "Production (log-q wall) array=$SLURM_ARRAY_TASK_ID event=$EVENT variant=$VARIANT host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-100}"
python -u "$RUNNER" \
  "$REPO_ROOT/$REL_CASE_DIR" \
  "$RESULTS_ROOT/$EVENT/$VARIANT" \
  --workers "${SLURM_CPUS_PER_TASK:-100}" \
  --start-method spawn \
  --resume
