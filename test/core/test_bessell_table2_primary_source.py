"""Bessell (1990) Table 2 as primary-source ground truth for any Bessell
response files dropped into jetfit/resources/filters/bessell/.

Always runs: structural checks on the transcribed table
(test/reference/bessell1990_table2.py).

Runs only when the SVO files exist (otherwise reported as UNAVAILABLE, never
as passed):
  * each Generic_Bessell.<X>.xml matches the paper's Table 2 value for value
    (U against UX; B against both B and BX, reporting which one SVO serves);
  * each file is tagged DetectorType=0 (energy counter), the convention the
    loader expects for Bessell curves;
  * get_bandpass('bessell-<x>') stores Table-2 value / lambda (up to an
    overall constant), i.e. the lambda x R(lambda) -> R(lambda) conversion.

The VOTables are read here with the standard library, independently of the
production loader, so a loader bug cannot hide a data mismatch.

Run:  python3 test_bessell_table2_primary_source.py /path/to/repo [stub_dir]
"""
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else ""
if STUBS:
    sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)
sys.path.insert(0, str(Path(REPO) / "test"))

from reference.bessell1990_table2 import TABLE2_NM  # noqa: E402

PASS = FAIL = UNAVAILABLE = 0


def check(label, condition):
    global PASS, FAIL
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{'PASS' if condition else 'FAIL'}] {label}")


def unavailable(label):
    global UNAVAILABLE
    UNAVAILABLE += 1
    print(f"[UNAVAILABLE] {label}")


def read_svo(path):
    root = ET.parse(str(path)).getroot()
    tag = lambda e: e.tag.rsplit("}", 1)[-1]
    params = {e.get("name"): e.get("value") for e in root.iter() if tag(e) == "PARAM"}
    fields = [e.get("name") for e in root.iter() if tag(e) == "FIELD"]
    rows = [[float(td.text) for td in tr if tag(td) == "TD"]
            for tr in root.iter() if tag(tr) == "TR"]
    data = np.array(rows, dtype=float)
    return params, data[:, fields.index("Wavelength")], data[:, fields.index("Transmission")]


print("=" * 90)
print("1. Transcribed Table 2 is structurally sound")
print("=" * 90)
for name, rows in TABLE2_NM.items():
    wl = np.array([r[0] for r in rows], float)
    val = np.array([r[1] for r in rows], float)
    check(f"{name}: wavelengths strictly increasing ({wl[0]:.0f}-{wl[-1]:.0f} nm)",
          bool(np.all(np.diff(wl) > 0)))
    check(f"{name}: peak normalized to 1.0, zero at both ends, all in [0, 1]",
          np.isclose(val.max(), 1.0) and val[0] == 0 and val[-1] == 0
          and bool(np.all((val >= 0) & (val <= 1))))
check("B and BX share a wavelength grid but differ (BX includes atmosphere)",
      [r[0] for r in TABLE2_NM["B"]] == [r[0] for r in TABLE2_NM["BX"]]
      and any(a[1] != b[1] for a, b in zip(TABLE2_NM["B"], TABLE2_NM["BX"])))

print()
print("=" * 90)
print("2. SVO Bessell files (if present) against the primary source")
print("=" * 90)
bessell_dir = Path(REPO) / "jetfit" / "resources" / "filters" / "bessell"
expected_columns = {"U": ["UX"], "B": ["B", "BX"], "V": ["V"], "R": ["R"], "I": ["I"]}
for band, candidates in expected_columns.items():
    path = bessell_dir / f"Generic_Bessell.{band}.xml"
    if not path.exists():
        unavailable(f"{path.name} not present -- fetch per RESPONSE_CURVE_PROVENANCE.md")
        continue
    params, wl_a, trans = read_svo(path)
    wl_nm = wl_a / 10.0
    matches = []
    for col in candidates:
        ref = TABLE2_NM[col]
        ref_wl = np.array([r[0] for r in ref], float)
        ref_val = np.array([r[1] for r in ref], float)
        if len(ref_wl) == len(wl_nm) and np.allclose(ref_wl, wl_nm) and np.allclose(ref_val, trans, atol=5e-4):
            matches.append(col)
    print(f"  {path.name}: DetectorType={params.get('DetectorType')!r}, matches Table 2 column(s) {matches}")
    check(f"{band}: SVO values equal Bessell (1990) Table 2 column "
          f"{matches[0] if len(matches) == 1 else matches} (candidates {'/'.join(candidates)})"
          + (" -- NOTE: this is BX, which includes atmosphere; Bessell Sec. 9 "
             "reserves BX for (U-B)" if matches == ["BX"] else ""),
          len(matches) == 1)
    check(f"{band}: tagged DetectorType=0 (energy counter)", params.get("DetectorType") == "0")
    try:
        from jetfit.core.bandpass import get_bandpass
        loaded = get_bandpass(f"bessell-{band.lower()}")
        ratio = loaded.effective_area_cm2 / (trans / wl_a)
        ok = np.allclose(ratio[np.isfinite(ratio) & (trans > 0)],
                         ratio[np.isfinite(ratio) & (trans > 0)][0], rtol=1e-10)
        check(f"{band}: loader stores Table-2 value / lambda", ok)
    except NotImplementedError as exc:
        unavailable(f"{band}: loader check needs real astropy ({exc})")
    except ValueError as exc:
        check(f"{band}: loader accepts the file (refused: {exc})", False)

print()
print(f"{'=' * 90}\n{PASS} passed, {FAIL} failed, {UNAVAILABLE} unavailable\n{'=' * 90}")
if FAIL:
    sys.exit(1)
