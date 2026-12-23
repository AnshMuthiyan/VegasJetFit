"""Bessell (1990) passband convention: Section 16 of the 2026-09-25
filter-integration audit, updated for the 2026-10 team decision ("the
response function and its provenance determine how it should be used").

See ``jetfit/core/bessell_convention.py``'s module docstring for what each
source establishes: Bessell (1990) itself (read in full; it does not state
the convention), Maiz Apellaniz (2014), Bessell & Murphy (2012) Eq. A9, and
SVO's DetectorType=0 tag on the Generic/Bessell curves.

Six checks:
  1. ``lambda_weighted_to_ordinary_response`` recovers the true response
     curve, up to the arbitrary overall constant that does not matter here
     (``photon_quadrature`` renormalizes regardless of input scale).
  2. Rejects mismatched wavelength/response shapes.
  3. Rejects non-positive wavelengths.
  4. Demonstrates the double-weighting bug is real and *measurable*:
     feeding a Bessell-convention curve into ``Bandpass`` unconverted
     silently turns the intended photon-weighted average into an
     energy-weighted one (Rule 6). The bug only produces a clearly
     measurable effect on a wide/steep-spectrum synthetic case (2000-9000
     A, spectral index -2.2); a narrower/shallower first attempt during
     this audit showed only a 0.66% difference and was discarded as an
     unconvincing demonstration -- kept here as a genuinely large (~15%)
     one instead.
  5. Diagnoses why: the wrong answer is the energy-weighted average of the
     true response.
  6. The production treatment: the curve is stored AS PUBLISHED with
     ``response_convention="energy"`` and integrated with the energy
     measure T/lambda^2; that equals the photon measure on T/lambda, and
     differs from the photon measure on T. Exercised through
     ``Bandpass.from_svo_votable(..., response_convention="energy")`` with
     a mocked ``parse_single_table``.
  7. The SVO DetectorType tag sets the convention by default; an untagged
     file is "unknown" and refuses to integrate; contradictions raise.

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_bessell_convention.py
"""
import sys

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)

import jetfit.core.bandpass as bandpass_module  # noqa: E402
from jetfit.core.bandpass import Bandpass  # noqa: E402
from jetfit.core.bessell_convention import (  # noqa: E402
    lambda_weighted_to_ordinary_response,
)

PASS = FAIL = 0


def check(label, condition):
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{status}] {label}")


print("=" * 100)
print("1. lambda_weighted_to_ordinary_response recovers the true response "
      "curve up to an arbitrary overall constant")
print("=" * 100)
wl = np.linspace(3000.0, 7000.0, 500)
r_true = np.exp(-((wl - 5500.0) / 800.0) ** 2) + 0.05
tabulated_bessell_style = wl * r_true  # Bessell's convention: lambda * R_true
recovered = lambda_weighted_to_ordinary_response(wl, tabulated_bessell_style)
ratio = recovered / r_true
check(
    "recovered curve is proportional to the true response curve (constant "
    "ratio across the whole grid)",
    np.allclose(ratio, ratio[0], rtol=1e-9),
)

print()
print("=" * 100)
print("2. Rejects mismatched wavelength/response shapes")
print("=" * 100)
try:
    lambda_weighted_to_ordinary_response(wl, tabulated_bessell_style[:-1])
    shape_mismatch_raised = False
except ValueError:
    shape_mismatch_raised = True
check("a shape mismatch between wavelength and response raises ValueError", shape_mismatch_raised)

print()
print("=" * 100)
print("3. Rejects non-positive wavelengths")
print("=" * 100)
bad_wl = wl.copy()
bad_wl[10] = 0.0
try:
    lambda_weighted_to_ordinary_response(bad_wl, tabulated_bessell_style)
    nonpositive_raised = False
except ValueError:
    nonpositive_raised = True
check("a non-positive wavelength entry raises ValueError", nonpositive_raised)

print()
print("=" * 100)
print("4. The double-weighting bug is real and measurable on a wide, "
      "steep-spectrum synthetic case")
print("=" * 100)
# Wide range (2000-9000 A) and a steep spectral index (-2.2): a narrower/
# shallower first attempt (4000-7000 A, index -1.3) only showed a 0.66%
# effect and was discarded as unconvincing -- this is the corrected,
# clearly-measurable construction.
wide_wl = np.linspace(2000.0, 9000.0, 4000)
wide_r_true = np.clip(1.0 - ((wide_wl - 5500.0) / 3200.0) ** 2, 0.0, None) ** 1.5 + 1e-4
wide_bessell_style = wide_wl * wide_r_true


def source_flux(w):
    return (w / 5500.0) ** (-2.2)


buggy_band = Bandpass("bessell_v_unconverted_BUG", wide_wl, wide_bessell_style, source_file=None)
wl_n_buggy, weight_n_buggy = buggy_band.photon_quadrature(None)
buggy_estimate = np.sum(source_flux(wl_n_buggy) * weight_n_buggy)

correct_response = lambda_weighted_to_ordinary_response(wide_wl, wide_bessell_style)
correct_band = Bandpass("bessell_v_corrected", wide_wl, correct_response, source_file=None)
wl_n_correct, weight_n_correct = correct_band.photon_quadrature(None)
correct_estimate = np.sum(source_flux(wl_n_correct) * weight_n_correct)

bug_rel_error = abs(buggy_estimate - correct_estimate) / abs(correct_estimate)
print(f"  feeding the tabulated (Bessell-convention) curve straight into "
      f"Bandpass, unconverted: {buggy_estimate:.6f}")
print(f"  correcting it first by dividing by lambda (photon measure):      "
      f"{correct_estimate:.6f}")
print(f"  relative difference: {bug_rel_error:.2%}")
check(
    "feeding an unconverted Bessell-convention curve into Bandpass produces "
    "a measurably different (>1%) photometric average than the corrected "
    "curve -- confirms the double-weighting bug is not a rounding-level "
    "concern",
    bug_rel_error > 0.01,
)

print()
print("=" * 100)
print("5. The buggy estimate matches an ENERGY-weighted average instead of "
      "the correct PHOTON-weighted one (diagnoses *why* it's wrong, not "
      "just *that* it's wrong)")
print("=" * 100)
# Energy-weighted average: weight by R_true(lambda) directly (no 1/lambda
# photon factor) -- this is what you get if photon_quadrature's one 1/lambda
# is applied to a curve that already silently divided lambda back out.
energy_weight = correct_response * np.gradient(wide_wl)
energy_weight = energy_weight / np.sum(energy_weight)
energy_weighted_estimate = np.sum(source_flux(wide_wl) * energy_weight)
buggy_vs_energy = abs(buggy_estimate - energy_weighted_estimate) / abs(energy_weighted_estimate)
correct_vs_energy = abs(correct_estimate - energy_weighted_estimate) / abs(energy_weighted_estimate)
print(f"  buggy estimate vs. true energy-weighted average:   {buggy_vs_energy:.2%} apart")
print(f"  corrected estimate vs. true energy-weighted average: {correct_vs_energy:.2%} apart")
check(
    "the buggy (unconverted) estimate lands much closer to the "
    "energy-weighted average than the corrected estimate does -- confirms "
    "the specific failure mode (photon weighting silently cancelled), not "
    "just an arbitrary discrepancy",
    buggy_vs_energy < correct_vs_energy,
)

print()
print("=" * 100)
print("6. Production treatment: as-published curve + energy measure (from_svo_votable with "
      "response_convention='energy', mocked parse_single_table)")
print("=" * 100)


class _FakeVOTableArray:
    def __init__(self, wavelength, transmission):
        self._data = {"Wavelength": wavelength, "Transmission": transmission}
        self.dtype = type("_D", (), {"names": tuple(self._data.keys())})()

    def __getitem__(self, key):
        return self._data[key]


class _FakeVOTable:
    def __init__(self, wavelength, transmission):
        self.array = _FakeVOTableArray(wavelength, transmission)


mock_wl = wide_wl
mock_bessell_style = wide_bessell_style

_original_parse = bandpass_module.parse_single_table
bandpass_module.parse_single_table = lambda path: _FakeVOTable(mock_wl, mock_bessell_style)
try:
    loaded = Bandpass.from_svo_votable(
        "fake/path/Generic_Bessell.V.xml", "bessell-v", response_convention="energy"
    )
finally:
    bandpass_module.parse_single_table = _original_parse

wl_e, w_e = loaded.quadrature(None)
energy_measure_estimate = np.sum(source_flux(wl_e) * w_e)
check("the curve is stored exactly as published (no rescaling at load)",
      np.allclose(loaded.effective_area_cm2, mock_bessell_style, rtol=1e-12))
check("loaded convention is 'energy'", loaded.response_convention == "energy")
check(
    "energy measure on the as-published curve == photon measure on the "
    "lambda-divided curve (the two descriptions of the same detector agree)",
    abs(energy_measure_estimate / correct_estimate - 1.0) < 1e-12,
)
check(
    "and differs measurably (>1%) from the photon measure applied to the "
    "as-published curve -- the alternative weighting is detectably wrong",
    abs(energy_measure_estimate / buggy_estimate - 1.0) > 0.01,
)
check(
    "the loaded Bandpass's canonical_name and source_file round-trip "
    "correctly through from_svo_votable",
    loaded.canonical_name == "bessell-v"
    and str(loaded.source_file) == "fake/path/Generic_Bessell.V.xml",
)
pivot_energy = loaded.pivot_wavelength_angstrom
pivot_photon_converted = correct_band.pivot_wavelength_angstrom
check("pivot under the energy convention equals the photon pivot of the "
      "lambda-divided curve (to trapezoid accuracy)",
      abs(pivot_energy / pivot_photon_converted - 1.0) < 1e-4)

print()
print("=" * 100)
print("7. SVO DetectorType tag (0: energy counter, 1: photon counter) drives "
      "the convention by default and blocks contradictory explicit settings")
print("=" * 100)
import tempfile  # noqa: E402
from pathlib import Path  # noqa: E402

from jetfit.core.bandpass import _svo_detector_type  # noqa: E402

hst_dir = Path(REPO) / "jetfit" / "resources" / "filters" / "hst_wfc3"
hst_tags = {p.name: _svo_detector_type(p) for p in sorted(hst_dir.glob("*.xml"))}
print(f"  bundled HST tags: {hst_tags}")
check(
    "the two bundled HST/WFC3 SVO files are tagged DetectorType=1 (photon "
    "counter), so the new default leaves their loading unchanged",
    len(hst_tags) == 2 and set(hst_tags.values()) == {"1"},
)

_SVO_TEMPLATE = """<?xml version="1.0"?>
<VOTABLE version="1.1"><RESOURCE type="results"><TABLE>
{param}
<FIELD name="Wavelength" datatype="double"/><FIELD name="Transmission" datatype="double"/>
<DATA><TABLEDATA><TR><TD>5000</TD><TD>1</TD></TR></TABLEDATA></DATA>
</TABLE></RESOURCE></VOTABLE>
"""


def _write_svo(tmpdir, name, detector_type):
    param = (
        "" if detector_type is None else
        f'<PARAM name="DetectorType" value="{detector_type}" datatype="char" arraysize="*">'
        "<DESCRIPTION>Detector type. 0:Energy counter, 1:Photon counter.</DESCRIPTION></PARAM>"
    )
    path = Path(tmpdir) / name
    path.write_text(_SVO_TEMPLATE.format(param=param))
    return path


def _load(path, **kwargs):
    original = bandpass_module.parse_single_table
    bandpass_module.parse_single_table = lambda p: _FakeVOTable(mock_wl, mock_bessell_style)
    try:
        return Bandpass.from_svo_votable(path, "test-band", **kwargs)
    finally:
        bandpass_module.parse_single_table = original


with tempfile.TemporaryDirectory() as tmp:
    energy = _write_svo(tmp, "energy.xml", "0")
    photon = _write_svo(tmp, "photon.xml", "1")
    untagged = _write_svo(tmp, "untagged.xml", None)

    check("tag reader returns '0', '1', None for energy/photon/untagged files",
          (_svo_detector_type(energy), _svo_detector_type(photon), _svo_detector_type(untagged))
          == ("0", "1", None))
    check("tag reader returns None for a missing file (no crash)",
          _svo_detector_type(Path(tmp) / "nope.xml") is None)

    check("energy-counter (DetectorType=0) file -> convention 'energy', values as published",
          _load(energy).response_convention == "energy"
          and np.allclose(_load(energy).effective_area_cm2, mock_bessell_style, rtol=1e-12))
    check("photon-counter (DetectorType=1) file -> convention 'photon'",
          _load(photon).response_convention == "photon")
    unknown_band = _load(untagged)
    check("untagged file -> convention 'unknown' (nothing assumed)",
          unknown_band.response_convention == "unknown")
    try:
        unknown_band.quadrature(None)
        refused = False
    except ValueError:
        refused = True
    check("an 'unknown' curve refuses to integrate", refused)
    check("an explicit convention on an untagged file is accepted and recorded",
          _load(untagged, response_convention="energy").response_convention == "energy")

    def _raises(**kwargs):
        try:
            _load(kwargs.pop("path"), **kwargs)
        except ValueError:
            return True
        return False

    check("explicit 'photon' on an energy-counter file raises",
          _raises(path=energy, response_convention="photon"))
    check("explicit 'energy' on a photon-counter file raises",
          _raises(path=photon, response_convention="energy"))
    check("explicit 'energy' on an energy-counter file is accepted (the Bessell "
          "branch of get_bandpass)",
          not _raises(path=energy, response_convention="energy"))

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
