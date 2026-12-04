#!/usr/bin/env bash
# Set up an isolated Python >= 3.11 virtual environment with VegasAfterglow==2.0.8 on UNC Sycamore.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../.." && pwd)}"
VENV_DIR="${VENV_DIR:-$REPO_ROOT/.venv_sycamore_vegas208}"

if [[ -z "${PYTHON_BIN:-}" ]]; then
  for cand in python3.13 python3.12 python3.11 python3; do
    if command -v "$cand" >/dev/null 2>&1; then
      if "$cand" -c 'import sys; raise SystemExit(0 if sys.version_info >= (3, 11) else 1)' >/dev/null 2>&1; then
        PYTHON_BIN="$cand"
        break
      fi
    fi
  done
fi

if [[ -z "${PYTHON_BIN:-}" ]] && command -v module >/dev/null 2>&1; then
  for mod in python/3.12 python/3.11 python; do
    if module load "$mod" >/dev/null 2>&1; then
      if command -v python3 >/dev/null 2>&1 && python3 -c 'import sys; raise SystemExit(0 if sys.version_info >= (3, 11) else 1)' >/dev/null 2>&1; then
        PYTHON_BIN="python3"
        break
      fi
    fi
  done
fi

if [[ -z "${PYTHON_BIN:-}" ]]; then
  echo "ERROR: Python >= 3.11 is required (for stdlib tomllib and VegasAfterglow==2.0.8)." >&2
  echo "Run 'module avail python' on Sycamore, load a Python >= 3.11 module, or set PYTHON_BIN=/path/to/python3.12." >&2
  exit 1
fi

echo "Using Python: $PYTHON_BIN ($($PYTHON_BIN --version))"
"$PYTHON_BIN" -m venv "$VENV_DIR"
# shellcheck source=/dev/null
source "$VENV_DIR/bin/activate"

python -m pip install --upgrade pip
python -m pip install \
  "VegasAfterglow==2.0.8" \
  "numpy>=1.26" \
  "scipy>=1.11" \
  "pandas>=2.0" \
  "matplotlib>=3.7" \
  "astropy>=5.3" \
  "dust-extinction>=1.2" \
  "synphot>=1.2" \
  "emcee>=3.1" \
  "ptemcee>=1.0.0" \
  "corner>=2.2" \
  "typing-extensions>=4.8"

python -c '
import VegasAfterglow, numpy, scipy, emcee, ptemcee, corner, dust_extinction, synphot
assert VegasAfterglow.__version__ == "2.0.8", VegasAfterglow.__version__
print("Verified VegasAfterglow==", VegasAfterglow.__version__)
'

# Pre-warm astropy/synphot cache on login node so compute nodes do not stall on filter downloads.
(
  cd "$REPO_ROOT"
  python -c '
from pathlib import Path
from jetfit.core.input import Observation
Observation.from_csv(Path("campaigns/sycamore_3model_vegas208/cases/050525A/wall/obs.csv"))
print("Warmed Observation filter cache successfully.")
'
)

echo "Environment ready at: $VENV_DIR"
