#!/usr/bin/env python3
"""One-command verification of a JetFit production install (any OS, no bash needed).

    python scripts/production/verify_production.py            # ~3-5 minutes

Runs, in order, and stops nothing on failure (prints a summary at the end):
  1. VegasAfterglow identity (version, package and native paths, native SHA-256).
  2. The VEGAS time-grid reproducer (must PASS on 2.0.8 or later).
  3. Production-infrastructure tests (responses, generic labels, preflight, host
     convention, provenance, output preservation).
  4. The scientific verification suites of RUN_TESTS.sh (standalone scripts and
     unittest files): attenuation, hydrogen, filter integration, extinction.
None of these import the plotting code or need network access, so missing
optional plotting packages (scienceplots, arviz versions) cannot block them.
The full `pytest test/` run additionally includes plotting/network tests; its
known results are listed in BOOTCAMP_QUICKSTART.md.
"""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = sys.executable
STANDALONE = (
    "test_hydrogen_bandpass_regression", "test_real_response_curves", "test_bandpass_convergence",
    "test_bandpass_selection", "test_independent_reference_integration",
    "test_adversarial_narrow_feature_undersampling", "test_bessell_convention",
    "test_bessell_table2_primary_source", "test_dust_hydrogen_ordering", "test_lamb_reichart_tophat",
    "test_trotter_filtered_vs_unfiltered_consistency", "test_photon_vs_energy_weighting",
    "test_sdss_bessell_uvot_white_slots", "test_units_and_frame_conversion",
)
UNITTEST = (
    "test/core/test_production_infrastructure.py",
    "test/mcmc/test_bandpass_numerics.py", "test/mcmc/test_bandpass_provenance.py",
    "test/mcmc/test_bandpass_selective_integration.py", "test/core/test_bandpass.py",
    "test/core/test_hydrogen_absorption.py", "test/core/test_hydrogen_absorption_audit.py",
    "test/mcmc/test_filter_integration_decisions.py", "test/mcmc/test_filter_integration_audit.py",
    "test/core/test_extinction.py", "test/core/test_extinction_full_original.py",
    "test/mcmc/test_trotter_extinction.py", "test/mcmc/test_extinction_model_selection.py",
    "test/test_run_metadata.py",
)


def run(label, cmd):
    env = dict(os.environ, PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get("PYTHONPATH", ""))
    print(f"\n=== {label} ===", flush=True)
    result = subprocess.run(cmd, cwd=ROOT, env=env)
    return result.returncode == 0


def main():
    results = {}
    results["vegas identity"] = run("VegasAfterglow identity", [PY, "-c",
        "import json; from jetfit.core.runtime import vegas_runtime; print(json.dumps(vegas_runtime(), indent=1))"])
    results["time-grid reproducer"] = run("VEGAS time-grid reproducer",
        [PY, "scripts/vegas208_verification/reproduce_vegas_time_grid.py", "--tolerance-percent", "0.1"])
    for t in UNITTEST:
        path = Path(t)
        results[t] = run(t, [PY, "-m", "unittest", "discover", "-s", str(path.parent),
                             "-p", path.name, "-t", str(path.parent)])
    for name in STANDALONE:
        results[name] = run(name, [PY, f"test/core/{name}.py", str(ROOT)])
    failed = [k for k, ok in results.items() if not ok]
    print("\n" + "=" * 70)
    print(f"{len(results) - len(failed)} of {len(results)} checks passed")
    for k in failed:
        print("  FAILED:", k)
    print("Note: test_bessell_table2_primary_source reports 5 checks UNAVAILABLE (it looks for SVO XML\n"
          "files; the bundled Bessell curves are checked against Table 2 in test_production_infrastructure).")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
