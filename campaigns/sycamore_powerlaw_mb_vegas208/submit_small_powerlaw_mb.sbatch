#!/bin/bash
#SBATCH --job-name=grb_plmb208
#SBATCH --partition=small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=25
#SBATCH --mem=80G
#SBATCH --time=5-00:00:00
#SBATCH --array=0-7
#SBATCH --output=logs/grb_plmb208_%A_%a.out
#SBATCH --error=logs/grb_plmb208_%A_%a.err

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$REPO_ROOT"
mkdir -p logs

VENV_PY="${REPO_ROOT}/.venv_sycamore_vegas208/bin/python"
if [ ! -x "$VENV_PY" ]; then
    echo "ERROR: Expected Sycamore venv python at $VENV_PY" >&2
    exit 1
fi

TASKS_FILE="${REPO_ROOT}/campaigns/sycamore_powerlaw_mb_vegas208/tasks.tsv"
TASK_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
LINE="$(awk -F'\t' -v id="$TASK_ID" 'NR > 1 && $1 == id { print; exit }' "$TASKS_FILE")"
if [ -z "$LINE" ]; then
    echo "ERROR: No task entry found for SLURM_ARRAY_TASK_ID=$TASK_ID in $TASKS_FILE" >&2
    exit 1
fi

IFS=$'\t' read -r ARRAY_ID EVENT VARIANT CASE_DIR OUT_DIR <<< "$LINE"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg

WORKERS="${SLURM_CPUS_PER_TASK:-25}"
echo "Starting array=${ARRAY_ID} event=${EVENT} variant=${VARIANT} host=$(hostname) cpus=${WORKERS}"

exec "$VENV_PY" "${REPO_ROOT}/campaigns/sycamore_3model_vegas208/run_sycamore_case.py" \
    "$CASE_DIR" \
    "$OUT_DIR" \
    --workers "$WORKERS" \
    --start-method spawn \
    --resume
