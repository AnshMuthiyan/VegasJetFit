"""Production infrastructure (2026-12-23): canonical responses, generic-label
policy, preflight, VEGAS runtime provenance and unsupported-option disclosure,
engine grid evaluation of band samples."""
import hashlib
import unittest
import warnings
from pathlib import Path

import numpy as np

from jetfit.core import bandpass as bp
from jetfit.core.bandpass import (
    CANONICAL_GENERIC_MAP, get_bandpass, normalize_generic_filter_policy,
    resolve_response,
)
import importlib.util as _ilu

# Load the primary-source table by path: some Python builds ship a stdlib
# package named ``test`` that would shadow this repository's test/ directory.
_spec = _ilu.spec_from_file_location(
    "bessell1990_table2", Path(__file__).resolve().parents[1] / "reference" / "bessell1990_table2.py")
_mod = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_mod)
TABLE2_NM = _mod.TABLE2_NM

ROOT = Path(__file__).resolve().parents[2]
FILTERS = ROOT / "jetfit" / "resources" / "filters"


class CanonicalResponseFiles(unittest.TestCase):
    def test_checksums_match_manifest(self):
        for family in ("sdss", "bessell", "twomass"):
            manifest = (FILTERS / family / "SHA256SUMS").read_text().split("\n")
            for line in filter(None, manifest):
                digest, name = line.split()
                data = (FILTERS / family / name).read_bytes()
                self.assertEqual(hashlib.sha256(data).hexdigest(), digest, name)

    def test_bessell_files_equal_primary_source_table2(self):
        # U is Bessell's UX column; B is B (not BX).
        for name, column in (("bessell-u", "UX"), ("bessell-b", "B"), ("bessell-v", "V"),
                             ("bessell-r", "R"), ("bessell-i", "I")):
            band = get_bandpass(name)
            ref = np.asarray(TABLE2_NM[column], float)
            np.testing.assert_allclose(band.wavelength_angstrom, ref[:, 0] * 10.0)
            np.testing.assert_allclose(band.effective_area_cm2, ref[:, 1], atol=1e-12)
            self.assertEqual(band.response_convention, "energy")

    def test_conventions_and_pivots(self):
        for b in "ugriz":
            self.assertEqual(get_bandpass(f"sdss-{b}").response_convention, "photon")
        # The official 2MASS RSRs are lambda-weighted (energy measure), but the
        # bundled speclite copies equal official / lambda (verified against the
        # IPAC tables, scripts/production/compare_response_tables.py), so they
        # are per-photon responses.
        iso = {"2mass-j": 12350.0, "2mass-h": 16620.0, "2mass-ks": 21590.0}
        for name, lam in iso.items():
            band = get_bandpass(name)
            self.assertEqual(band.response_convention, "photon")
            self.assertLess(abs(band.pivot_wavelength_angstrom / lam - 1.0), 0.02, name)
        self.assertLess(abs(get_bandpass("bessell-v").pivot_wavelength_angstrom - 5478) , 15)

    def test_bundled_curves_never_unknown(self):
        for name in bp._CANONICAL_FILES:
            self.assertIn(get_bandpass(name).response_convention, ("photon", "energy"))


class PrimaryTableSpotChecks(unittest.TestCase):
    def test_twomass_bundled_equals_official_divided_by_lambda(self):
        from scripts.production.compare_response_tables import twomass_spot
        for band, r in twomass_spot().items():
            self.assertLess(r["spread_if_divided_by_lambda"], 0.01, band)
            self.assertGreater(r["spread_if_same_table"], 0.1, band)

    def test_sdss_airmass_13_matches_published_transparency(self):
        try:
            import speclite  # noqa: F401  (no-atmosphere reference lives there)
        except ImportError:
            self.skipTest("speclite not installed")
        from scripts.production.compare_response_tables import sdss_atmosphere_spot
        for band, dev in sdss_atmosphere_spot().items():
            self.assertLess(dev, 0.005, band)


class GenericLabelPolicy(unittest.TestCase):
    def test_none_policy_keeps_generic_labels_monochromatic(self):
        band, info = resolve_response("r", 4.8e14, "none")
        self.assertIsNone(band)
        self.assertEqual(info["kind"], "monochromatic")

    def test_canonical_policy_is_case_sensitive(self):
        self.assertEqual(resolve_response("r", 4.8e14, "canonical")[1]["response"], "sdss-r")
        self.assertEqual(resolve_response("R", 4.6e14, "canonical")[1]["response"], "bessell-r")
        self.assertEqual(resolve_response("Rc", 4.6e14, "canonical")[1]["response"], "bessell-r")
        self.assertEqual(resolve_response("Ic", 3.7e14, "canonical")[1]["response"], "bessell-i")
        self.assertEqual(resolve_response("K", 1.4e14, "canonical")[1]["response"], "2mass-ks")
        for label, info in ((l, resolve_response(l, None, "canonical")[1]) for l in CANONICAL_GENERIC_MAP):
            self.assertEqual(info["kind"], "canonical_approximation", label)

    def test_upper_case_U_is_never_mapped(self):
        band, info = resolve_response("U", 8.3e14, "canonical")
        self.assertIsNone(band)

    def test_radio_labels_never_integrated(self):
        for label, nu in (("K", 2.2e10), ("W", 9.7e10), ("Ka", 2.29e11)):
            band, info = resolve_response(label, nu, "canonical")
            self.assertIsNone(band, label)
            self.assertIn("radio", info["reason"])

    def test_frequency_mismatch_is_a_problem(self):
        band, info = resolve_response("r", 1.4e14, "canonical")   # r label at K-band frequency
        self.assertIn("problem", info)

    def test_instrument_labels_unchanged(self):
        band, info = resolve_response("uvot-u", 8.6e14, "canonical")
        self.assertEqual(info["kind"], "instrument")

    def test_override_takes_precedence_and_unknown_override_flagged(self):
        band, info = resolve_response("i", 3.9e14, "canonical", {"i": "hst-wfc3-uvis2-f775w"})
        self.assertEqual((info["kind"], info["response"]), ("override", "hst-wfc3-uvis2-f775w"))
        band, info = resolve_response("i", 3.9e14, "canonical", {"i": "no-such-filter"})
        self.assertIsNone(band)
        self.assertIn("problem", info)

    def test_policy_names(self):
        self.assertEqual(normalize_generic_filter_policy(None), "none")
        with self.assertRaises(ValueError):
            normalize_generic_filter_policy("sdss")


class UnsupportedVegasOptions(unittest.TestCase):
    def setUp(self):
        from jetfit.core import runtime
        self.runtime = runtime
        runtime._RECORD.clear()

    def test_unsupported_nondefault_option_warns_and_is_recorded(self):
        rt = self.runtime
        with unittest.mock.patch.object(rt, "engine_supports", lambda opt: False):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                kw = rt.radiation_kwargs({"eps_e": 0.1},
                                         {"smooth_fast_to_slow_transition": True, "cmb_cooling": False})
        self.assertEqual(kw, {"eps_e": 0.1})
        self.assertEqual(sum(isinstance(w.message, rt.VegasOptionWarning) for w in caught), 1)
        rec = rt.unsupported_options()
        self.assertTrue(rec["smooth_fast_to_slow_transition"]["nondefault_requested_but_not_applied"])
        self.assertFalse(rec["cmb_cooling"]["nondefault_requested_but_not_applied"])

    def test_supported_option_is_passed(self):
        rt = self.runtime
        with unittest.mock.patch.object(rt, "engine_supports", lambda opt: True):
            kw = rt.radiation_kwargs({}, {"cmb_cooling": True})
        self.assertEqual(kw, {"cmb_cooling": True})

    def test_runtime_identifies_native_binary(self):
        info = self.runtime.vegas_runtime()
        if not info.get("available"):
            self.skipTest("VegasAfterglow not installed")
        self.assertEqual(len(info["native_sha256"]), 64)
        self.assertTrue(info["package_and_native_same_directory"])


class Preflight(unittest.TestCase):
    """Preflight on a real configuration (GRB 220101A, FireballModel: no VEGAS needed)."""

    @classmethod
    def setUpClass(cls):
        from jetfit.ampy import Ampy
        cls.Ampy = Ampy
        cls.obs = ROOT / "jetfit/resources/grbs/220101A/220101A.csv"
        cls.toml = ROOT / "jetfit/resources/grbs/220101A/parameters.toml"

    def _ampy(self, **kw):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return self.Ampy(self.obs, self.toml, **kw)

    def test_legacy_mode_reports_but_does_not_raise(self):
        from jetfit.core.preflight import run_preflight
        a = self._ampy(bandpass_integration="none")
        rep = run_preflight(a.mcmc.models, a.mcmc.params, mode="legacy")
        self.assertEqual(rep["run_class"], "legacy_or_exploratory")

    def test_production_refuses_monochromatic_generic_labels_and_missing_igm(self):
        from jetfit.core.preflight import PreflightError, run_preflight
        a = self._ampy(bandpass_integration="verified", generic_filter_policy="none")
        with self.assertRaises(PreflightError) as ctx:
            run_preflight(a.mcmc.models, a.mcmc.params, mode="production")
        text = str(ctx.exception)
        self.assertIn("generic labels", text)
        self.assertIn("Ly-alpha", text)

    def test_production_passes_with_canonical_policy_and_igm(self):
        from jetfit.core.preflight import run_preflight
        a = self._ampy(bandpass_integration="verified", generic_filter_policy="canonical",
                       igm_absorption_model="inoue2014")
        theta = [p.prior.initial_guess if getattr(p.prior, "initial_guess", None) is not None
                 else 0.5 * (p.prior.lower + p.prior.upper) for p in a.mcmc.params.fitting]
        rep = run_preflight(a.mcmc.models, a.mcmc.params, mode="production", reference_theta=theta)
        self.assertEqual(rep["run_class"], "production")
        self.assertTrue(rep["finite_at_reference"])
        kinds = {b: e["assignment"] for b, e in rep["bands"].items()}
        self.assertEqual(kinds["r"], "canonical_approximation")

    def test_band_treatment_reports_assignment(self):
        a = self._ampy(bandpass_integration="verified", generic_filter_policy="canonical",
                       igm_absorption_model="inoue2014")
        rep = a.mcmc.models.bandpass_treatment(4.61)
        self.assertEqual(rep["J"]["response_name"], "2mass-j")
        self.assertEqual(rep["J"]["treatment"], "integrated")
        self.assertEqual(rep["J"]["response_assignment"], "canonical_approximation")


import unittest.mock  # noqa: E402

if __name__ == "__main__":
    unittest.main()


class HostFluxConvention(unittest.TestCase):
    """GRB 090424 FireballModel config: fitted r_host/i_host terms, E(B-V)_MW = 0.022."""

    def _ampy(self, convention, bandpass="none"):
        from jetfit.ampy import Ampy
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return Ampy(ROOT / "jetfit/resources/grbs/090424/090424.csv",
                        ROOT / "jetfit/resources/grbs/090424/parameters.toml",
                        bandpass_integration=bandpass, generic_filter_policy="canonical",
                        host_flux_convention=convention)

    def test_observed_and_intrinsic_differ_by_mw_on_host_term(self):
        a_obs, a_int = self._ampy("observed"), self._ampy("intrinsic")
        p = a_obs.mcmc.params
        theta = np.array([q.prior.initial_guess if getattr(q.prior, "initial_guess", None) is not None
                          else 0.5 * (q.prior.lower + q.prior.upper) for q in p.fitting])
        sample = p.samples_to_dict(theta)
        f_obs = a_obs.mcmc.models.model(sample)
        f_int = a_int.mcmc.models.model(sample)
        rows = np.zeros(f_obs.size, bool)
        for name, mask in a_obs.mcmc.models.obs.hosts.items():
            rows |= np.asarray(mask, bool)
        self.assertTrue(rows.any())
        np.testing.assert_allclose(f_obs[~rows], f_int[~rows], rtol=1e-12)
        self.assertTrue(np.all(f_obs[rows] > f_int[rows]))   # MW dims the intrinsic host only

    def test_unset_convention_defaults_to_historical_intrinsic_and_is_reported(self):
        from jetfit.core.preflight import run_preflight
        a = self._ampy(None, bandpass="verified")
        m = a.mcmc.models
        self.assertEqual((m.host_flux_convention, m.host_flux_convention_origin),
                         ("intrinsic", "default_historical"))
        rep = run_preflight(m, a.mcmc.params, mode="legacy")
        self.assertTrue(any("host_flux_convention not set" in w for w in rep["warnings"]))

    def test_monochromatic_rows_unchanged_from_historical_order(self):
        # Historical code: host added, then MW on every row. With integration
        # off, the default must reproduce that exactly.
        a_def, a_int = self._ampy(None), self._ampy("intrinsic")
        p = a_def.mcmc.params
        theta = np.array([q.prior.initial_guess if getattr(q.prior, "initial_guess", None) is not None
                          else 0.5 * (q.prior.lower + q.prior.upper) for q in p.fitting])
        sample = p.samples_to_dict(theta)
        np.testing.assert_array_equal(a_def.mcmc.models.model(sample), a_int.mcmc.models.model(sample))


class OutputPreservationAndIdentity(unittest.TestCase):
    def test_existing_outputs_are_copied_before_a_rerun(self):
        import json as _json
        import tempfile
        from jetfit.run import preserve_previous_outputs
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            self.assertIsNone(preserve_previous_outputs(d, "X", resume=False))
            (d / "X_chain.h5").write_bytes(b"chain-v1")
            (d / "chain.npz").write_bytes(b"pt-v1")
            (d / "pt_resume_state.npz").write_bytes(b"state-v1")
            archive = preserve_previous_outputs(d, "X", resume=True)
            self.assertEqual((archive / "X_chain.h5").read_bytes(), b"chain-v1")
            self.assertEqual((archive / "chain.npz").read_bytes(), b"pt-v1")
            self.assertTrue((d / "pt_resume_state.npz").exists())   # original kept for --resume
            manifest = _json.loads((archive / "PRESERVED.json").read_text())
            self.assertEqual(manifest["reason"], "resume")

    def test_dylan_class_on_official_engine_is_labelled(self):
        from jetfit.core import runtime
        try:
            from jetfit.models.powerlawJetVegasDylanSpectrum import PowerlawJetVegasDylanSpectrumModel
        except Exception:
            self.skipTest("VegasAfterglow model unavailable")
        with unittest.mock.patch.object(runtime, "engine_supports", lambda opt: False):
            ident = runtime.model_identity(PowerlawJetVegasDylanSpectrumModel)
        self.assertFalse(ident["name_matches_spectrum"])
        self.assertIn("NOT available", ident["effective_spectrum"])
        from jetfit.models.fireball import FireballModel
        self.assertNotIn("name_matches_spectrum", runtime.model_identity(FireballModel))

    def test_band_metadata_carries_file_and_checksum(self):
        band, info = resolve_response("r", 4.8e14, "canonical")
        self.assertEqual(info["file_relative"], "jetfit/resources/filters/sdss/sdss2010-r.ecsv")
        self.assertEqual(info["file_sha256"],
                         hashlib.sha256((FILTERS / "sdss" / "sdss2010-r.ecsv").read_bytes()).hexdigest())
