"""Unit tests for pre-run CSV duplicate filtering and repo-wide CSV deduplication."""

from __future__ import annotations

from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from jetfit.core.input import Observation


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


class TestCSVDeduplication(unittest.TestCase):
    def test_from_csv_ignores_duplicates_and_prints_notice(self):
        csv_text = (
            "Time,TimeUnits,Value,ValueLower,ValueUpper,ValueUnits,ValueType,"
            "Wave,WaveLower,WaveUpper,WaveUnits,Filter,CalGroup,SlopGroup,Include\n"
            "100.0,s,1.5,0.1,0.1,mJy,Spectral Flux,4.35E+14,,,Hz,R,R_offset,slop,1\n"
            "100.0,s,1.5,0.1,0.1,mJy,Spectral Flux,4.35E+14,,,Hz,R,R_offset,slop,1\n"
            "200.0,s,5.25e-10,1.15e-10,1.15e-10,erg cm-2 s-1,Integrated Flux,,7.25e+16,2.42e+18,Hz,xray,,slop,1\n"
            "200.0,s,5.25e-10,1.15e-10,1.15e-10,erg cm-2 s-1,Integrated Flux,,7.25e+16,2.42e+18,Hz,xray,,slop,1\n"
            "50.0,s,2.0,0.2,0.2,mJy,Spectral Flux,4.35E+14,,,Hz,R,R_offset,slop,0\n"
            "50.0,s,2.0,0.2,0.2,mJy,Spectral Flux,4.35E+14,,,Hz,R,R_offset,slop,0\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "dup.csv"
            p.write_text(csv_text, encoding="utf-8", newline="\n")

            buf = io.StringIO()
            with redirect_stdout(buf):
                obs = Observation.from_csv(p)
            self.assertEqual(obs.duplicates_removed, 3)
            self.assertEqual(len(obs.get_data("all")), 3)
            self.assertEqual(obs.length, 2)
            self.assertEqual(obs.duplicate_row_indices, [3, 5, 7])
            self.assertIn("[CSVReader] Ignored 3 duplicate observation row(s)", buf.getvalue())

            obs_raw = Observation.from_csv(p, drop_duplicates=False)
            self.assertEqual(obs_raw.duplicates_removed, 0)
            self.assertEqual(len(obs_raw.get_data("all")), 6)
            self.assertEqual(obs_raw.length, 4)

    def test_from_csv_ignores_duplicates_with_trailing_empty_commas(self):
        csv_text = (
            "Time,TimeUnits,Value,ValueLower,ValueUpper,ValueUnits,ValueType,"
            "Wave,WaveLower,WaveUpper,WaveUnits,Filter,CalGroup,SlopGroup,Include,,,,\n"
            "4492.8,s,3.373,0.062,0.062,mJy,Spectral Flux,4.90E+14,,,Hz,r,r_offset,slop,1,,,,\n"
            "4492.8,s,3.373,0.062,0.062,mJy,Spectral Flux,4.90E+14,,,Hz,r,r_offset,slop,1,,,,\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "trailing.csv"
            p.write_text(csv_text, encoding="utf-8", newline="\n")
            buf = io.StringIO()
            with redirect_stdout(buf):
                obs = Observation.from_csv(p)
            self.assertEqual(obs.duplicates_removed, 1)
            self.assertEqual(obs.length, 1)

    def test_no_exact_duplicate_lines_in_resources_or_campaigns(self):
        offenders = []
        for sub in ("jetfit/resources", "campaigns"):
            root = REPO_ROOT / sub
            for p in sorted(root.rglob("*.csv")):
                lines = [
                    ln for ln in p.read_text(encoding="utf-8", errors="replace").splitlines()
                    if ln.strip() != ""
                ]
                if len(lines) <= 1:
                    continue
                body = lines[1:]
                if len(body) != len(set(body)):
                    offenders.append((p.relative_to(REPO_ROOT).as_posix(), len(body) - len(set(body))))
        self.assertEqual(offenders, [], f"Found remaining duplicate CSV lines: {offenders[:10]}")

    def test_all_sycamore_case_json_sha256_match(self):
        mismatches = []
        for cj_path in sorted((REPO_ROOT / "campaigns").glob("sycamore_*/cases/*/*/case.json")):
            cj = json.loads(cj_path.read_text(encoding="utf-8"))
            sha_map = cj.get("sha256") or {}
            for fname, expected in sha_map.items():
                fpath = cj_path.parent / fname
                if not fpath.is_file():
                    mismatches.append((cj_path.relative_to(REPO_ROOT).as_posix(), fname, "missing"))
                    continue
                actual = _sha256(fpath)
                if actual != expected:
                    mismatches.append((cj_path.relative_to(REPO_ROOT).as_posix(), fname, f"{actual} != {expected}"))
        self.assertEqual(mismatches, [], f"Found case.json sha256 mismatches: {mismatches[:10]}")


if __name__ == "__main__":
    unittest.main()
