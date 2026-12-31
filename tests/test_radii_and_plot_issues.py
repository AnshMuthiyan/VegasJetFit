"""Unit tests for radii() anchor/theta fallback and PlotIssueCollector capture."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
import warnings

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from campaigns.sycamore_3model_vegas208.plot_sycamore_case import PlotIssueCollector
from jetfit.models.powerlawVegas import powerlawVegasModel


class _FakeVegasModel:
    def __init__(self, r_grid, t_grid, theta):
        self.r_grid = np.asarray(r_grid, dtype=float)
        self.t_grid = np.asarray(t_grid, dtype=float)
        self.theta = np.asarray(theta, dtype=float)
        self.calls: list[tuple[float, float]] = []

    def details(self, t_min, t_max):
        self.calls.append((float(t_min), float(t_max)))
        fwd = SimpleNamespace(r=self.r_grid, t_obs=self.t_grid)
        return SimpleNamespace(fwd=fwd, theta=self.theta)


class _DummyModel:
    def __init__(self, vegas_model, theta_c=0.05, theta_v=0.01, request_anchor_seconds=None):
        self.vegas_model = vegas_model
        self.theta_c = theta_c
        self.theta_v = theta_v
        self.request_anchor_seconds = request_anchor_seconds


class TestRadiiSelection(unittest.TestCase):
    def test_uses_theta0_when_finite_and_passes_anchor(self):
        t_obs = np.geomspace(0.01, 1e6, 20)
        r_ok = 1e16 * (t_obs / 0.01) ** 0.25
        r_grid = np.stack([r_ok, r_ok * 2.0])[None, :, :]
        t_grid = np.stack([t_obs, t_obs])[None, :, :]
        theta = np.array([1e-6, 0.01])

        fake = _FakeVegasModel(r_grid, t_grid, theta)
        model = _DummyModel(fake, theta_c=0.05, theta_v=0.01, request_anchor_seconds=0.01)
        req_days = np.array([100.0, 1000.0, 10000.0]) / 86400.0

        r_out, diag = powerlawVegasModel.radii(model, req_days, return_diagnostics=True)
        self.assertEqual(fake.calls[0][0], 0.01)
        self.assertAlmostEqual(fake.calls[0][1], 10000.0)
        self.assertEqual(diag["selected_theta_index"], 0)
        self.assertFalse(diag["theta0_had_nan"])
        self.assertEqual(diag["nan_theta_cells"], 0)
        self.assertEqual(diag["finite_interpolated_points"], 3)
        self.assertAlmostEqual(diag["anchor_seconds_used"], 0.01)
        self.assertTrue(np.allclose(r_out, np.interp(req_days * 86400.0, t_obs, r_ok), rtol=1e-12))

    def test_falls_back_to_nearest_finite_core_los_theta_when_theta0_has_nan(self):
        t_obs = np.geomspace(1.0, 1e6, 20)
        r_base = 1e16 * (t_obs) ** 0.25
        r0 = r_base.copy()
        r0[-5:] = np.nan
        r1 = r_base * 1.05
        r2 = r_base * 1.10
        r3 = r_base * 0.5
        r_grid = np.stack([r0, r1, r2, r3])[None, :, :]
        t_grid = np.stack([t_obs, t_obs, t_obs, t_obs])[None, :, :]
        theta = np.array([1e-6, 0.008, 0.011, 0.2])

        fake = _FakeVegasModel(r_grid, t_grid, theta)
        model = _DummyModel(fake, theta_c=0.05, theta_v=0.01, request_anchor_seconds=None)
        req_days = np.array([10.0, 1000.0, 1e5]) / 86400.0

        r_out, diag = powerlawVegasModel.radii(model, req_days, return_diagnostics=True)
        self.assertTrue(diag["theta0_had_nan"])
        self.assertEqual(diag["nan_theta_cells"], 1)
        # theta[2] = 0.011 is closest to ref_theta = min(theta_v=0.01, theta_c=0.05) = 0.01
        self.assertEqual(diag["selected_theta_index"], 2)
        self.assertAlmostEqual(diag["selected_theta_rad"], 0.011)
        self.assertEqual(diag["finite_interpolated_points"], 3)
        self.assertTrue(np.allclose(r_out, np.interp(req_days * 86400.0, t_obs, r2), rtol=1e-12))

    def test_does_not_extrapolate_stalled_track_flat(self):
        t_obs = np.geomspace(1.0, 100.0, 10)
        r0 = 1e16 * t_obs ** 0.25
        r0[6:] = np.nan
        r_grid = np.stack([r0])[None, :, :]
        t_grid = np.stack([t_obs])[None, :, :]
        theta = np.array([1e-6])

        fake = _FakeVegasModel(r_grid, t_grid, theta)
        model = _DummyModel(fake, theta_c=0.05, theta_v=0.01)
        req_days = np.array([5.0, 1000.0]) / 86400.0

        r_out, diag = powerlawVegasModel.radii(model, req_days, return_diagnostics=True)
        self.assertTrue(np.isfinite(r_out[0]))
        self.assertTrue(np.isnan(r_out[1]))
        self.assertEqual(diag["finite_interpolated_points"], 1)
        self.assertEqual(diag["requested_points"], 2)


class TestPlotIssueCollector(unittest.TestCase):
    def test_captures_python_warning_native_stderr_and_fatal_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "plots"
            collector = PlotIssueCollector("111228A", "wall_hires")

            with collector.stage("test_warnings"):
                warnings.warn("divide by zero encountered in log10", RuntimeWarning)
                warnings.warn("divide by zero encountered in log10", RuntimeWarning)
                # Write directly to FD 2 to simulate C++ VegasAfterglow stderr output.
                raw = (
                    b"Warning: reverse shock ODE stalled (dt below time ulp) at (i=0, j=140), giving up\n"
                    b"Warning: reverse shock ODE stalled (dt below time ulp) at (i=0, j=144), giving up\n"
                )
                os.write(sys.stderr.fileno(), raw)

            with self.assertRaises(ValueError):
                with collector.stage("fatal_stage", fatal=True, out_dir=out_dir):
                    raise ValueError("synthetic fatal boom")

            jpath = out_dir / "plot_issues.json"
            tpath = out_dir / "plot_issues.txt"
            self.assertTrue(jpath.is_file())
            self.assertTrue(tpath.is_file())

            data = json.loads(jpath.read_text(encoding="utf-8"))
            self.assertEqual(data["status"], "errors")
            self.assertEqual(data["error_count"], 1)
            self.assertEqual(data["warning_count"], 2)
            self.assertEqual(data["total_occurrences"], 5)

            by_code = {item["code"]: item for item in data["issues"]}
            self.assertEqual(by_code["RuntimeWarning"]["count"], 2)
            self.assertEqual(by_code["NativeWarning"]["count"], 2)
            self.assertIn("at (i=*, j=*)", by_code["NativeWarning"]["message"])
            self.assertEqual(by_code["ValueError"]["severity"], "ERROR")
            self.assertIn("synthetic fatal boom", by_code["ValueError"]["message"])

            txt = tpath.read_text(encoding="utf-8")
            self.assertIn("Status: ERRORS", txt)
            self.assertIn("NativeWarning (x2)", txt)
            self.assertIn("ValueError: synthetic fatal boom", txt)


if __name__ == "__main__":
    unittest.main()
