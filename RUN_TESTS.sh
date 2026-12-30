#!/usr/bin/env bash
# Run the filter-integration verification tests against a repo with the change set installed.
#   ./RUN_TESTS.sh /path/to/VegasJetFit
# Needs Python >= 3.12 with your normal JetFit requirements (numpy, scipy, astropy, emcee,
# dust_extinction). sandbox_only_stubs/ is NOT needed on your machine.
# Also run your usual full suite afterwards:  python -m pytest test/
set -u
REPO="$(cd "${1:?usage: RUN_TESTS.sh /path/to/repo}" && pwd)"
PY="${PYTHON:-python3}"
PASS=0; FAIL=0; FAILED=()
echo "### Standalone verification scripts (print PASS/FAIL per check; exit non-zero on any FAIL)"
for f in test_hydrogen_bandpass_regression test_real_response_curves test_bandpass_convergence \
         test_bandpass_selection test_independent_reference_integration \
         test_adversarial_narrow_feature_undersampling test_bessell_convention \
         test_bessell_table2_primary_source test_dust_hydrogen_ordering test_lamb_reichart_tophat \
         test_trotter_filtered_vs_unfiltered_consistency test_photon_vs_energy_weighting \
         test_sdss_bessell_uvot_white_slots test_units_and_frame_conversion; do
    echo "=== $f ==="
    if (cd "$REPO" && "$PY" "test/core/$f.py" "$REPO"); then PASS=$((PASS+1)); else FAIL=$((FAIL+1)); FAILED+=("$f"); fi
done
echo "### unittest suites"
for t in test/mcmc/test_bandpass_numerics.py test/mcmc/test_bandpass_provenance.py \
         test/mcmc/test_bandpass_selective_integration.py test/core/test_bandpass.py \
         test/core/test_hydrogen_absorption.py test/core/test_hydrogen_absorption_audit.py \
         test/mcmc/test_filter_integration_decisions.py test/mcmc/test_filter_integration_audit.py \
         test/core/test_extinction.py test/core/test_extinction_full_original.py \
         test/mcmc/test_trotter_extinction.py test/mcmc/test_extinction_model_selection.py \
         test/test_run_metadata.py; do
    echo "=== $t ==="
    if (cd "$REPO" && PYTHONPATH="$REPO${PYTHONPATH:+:$PYTHONPATH}" "$PY" -m unittest discover -s "$(dirname "$t")" -p "$(basename "$t")" -t "$(dirname "$t")"); then
        PASS=$((PASS+1)); else FAIL=$((FAIL+1)); FAILED+=("$t"); fi
done
echo "===================================="
echo "$PASS files passed, $FAIL files failed"
[ "$FAIL" -eq 0 ] || printf '  failed: %s\n' "${FAILED[@]}"
echo "Note: test_bessell_table2_primary_source reports 5 checks UNAVAILABLE until the Bessell"
echo "      files are added; those are not passes."
[ "$FAIL" -eq 0 ]
