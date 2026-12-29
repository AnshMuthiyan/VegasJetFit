#!/usr/bin/env bash
# Submit the 13 remaining non-spreading Wave v2 VegasAfterglow 2.0.8 jobs on UNC Sycamore small (25 cores, 7 concurrent = 175 CPUs peak).
# Combined with submit_batch_50c.sbatch (50 CPUs) and the 1 remaining non-spreading 050922C/wall_free_q_log job (25 CPUs), total peak = 250 CPUs.
#SBATCH --job-name=grb_wv2ns_s25
#SBATCH --partition=small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=25
#SBATCH --mem=80G
#SBATCH --time=5-00:00:00
#SBATCH --array=0-12%7
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
if [[ -f "$SUBMIT_DIR/campaigns/sycamore_wave_v2_nospread_vegas208/tasks_small_25c.tsv" ]]; then
  REPO_ROOT="$SUBMIT_DIR"
elif [[ -f "$SUBMIT_DIR/tasks_small_25c.tsv" ]]; then
  REPO_ROOT="$(cd "$SUBMIT_DIR/../.." && pwd)"
else
  echo "ERROR: Could not locate VegasJetFit repo root from $SUBMIT_DIR" >&2
  exit 1
fi

TASKS_FILE="$REPO_ROOT/campaigns/sycamore_wave_v2_nospread_vegas208/tasks_small_25c.tsv"
RUNNER="$REPO_ROOT/campaigns/sycamore_3model_vegas208/run_sycamore_case.py"
VENV_DIR="${VENV_DIR:-$REPO_ROOT/.venv_sycamore_vegas208}"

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
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1

TASK_LINE="$(awk -F'\t' -v id="$SLURM_ARRAY_TASK_ID" 'NR>1 && $1==id {print $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6}' "$TASKS_FILE")"
if [[ -z "$TASK_LINE" ]]; then
  echo "ERROR: No task entry for SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID in $TASKS_FILE" >&2
  exit 1
fi
IFS=$'\t' read -r EVENT VARIANT REL_CASE_DIR REL_OUT_DIR PRIO <<< "$TASK_LINE"

mkdir -p "$REPO_ROOT/$REL_OUT_DIR"
echo "Wave v2 NO-SPREAD (small 25c) P=$PRIO array=$SLURM_ARRAY_TASK_ID event=$EVENT variant=$VARIANT host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-25}"
python -u "$RUNNER" \
  "$REPO_ROOT/$REL_CASE_DIR" \
  "$REPO_ROOT/$REL_OUT_DIR" \
  --workers "${SLURM_CPUS_PER_TASK:-25}" \
  --start-method spawn \
  --resume \
  2> >(grep -v '^Warning: reverse shock ODE' >&2 || true)
