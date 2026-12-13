#!/usr/bin/env bash
# Submit a 1-task pilot for free-q spheroidal wall (050525A/wall_free_q) on 100 cores on UNC Sycamore lowpri.
#SBATCH --job-name=grb_fq_pilot
#SBATCH --partition=lowpri
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=100
#SBATCH --mem=240G
#SBATCH --time=01:00:00
#SBATCH --array=0
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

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

echo "Free-q pilot array=$SLURM_ARRAY_TASK_ID event=$EVENT variant=$VARIANT host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-100}"
python -u "$RUNNER" \
  "$REPO_ROOT/$REL_CASE_DIR" \
  "$RESULTS_ROOT/$EVENT/$VARIANT" \
  --workers "${SLURM_CPUS_PER_TASK:-100}" \
  --start-method spawn \
  --pilot
