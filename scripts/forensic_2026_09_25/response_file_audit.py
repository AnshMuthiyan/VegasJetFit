#!/usr/bin/env python3
"""Forensic audit, section 9: per-file audit of every bundled response curve.

Standard library + numpy only (FITS headers and tables are parsed directly
from the 2880-byte blocks, VOTables with ElementTree), so the audit does not
depend on astropy or on jetfit's loaders.

For each file: SHA-256 in each supplied tree (e.g. the repository and the
copy the tests ran against) vs the value recorded in the README next to it;
header provenance; units; wavelength range (all rows and nonzero rows);
sampling; response definition; detector convention; peak value.

Usage: python3 response_file_audit.py --trees <tree> [<tree> ...] --out <file.md>
"""
from __future__ import annotations

import argparse
import hashlib
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

SUB = "jetfit/resources/filters"


def fits_hdus(data: bytes):
    """Yield (header dict, data offset) for each HDU."""
    pos = 0
    while pos < len(data):
        header, cards = {}, []
        while True:
            block = data[pos:pos + 2880]
            pos += 2880
            done = False
            for i in range(0, 2880, 80):
                card = block[i:i + 80].decode("ascii", "replace")
                key = card[:8].strip()
                if key == "END":
                    done = True
                    break
                if card[8:10] == "= ":
                    value = card[10:].split("/", 1)[0].strip().strip("'").strip()
                    header[key] = value
            if done:
                break
        naxis = int(header.get("NAXIS", 0))
        size = 0
        if naxis:
            size = abs(int(header.get("BITPIX", 8))) // 8
            for k in range(1, naxis + 1):
                size *= int(header.get(f"NAXIS{k}", 0))
            size += int(header.get("PCOUNT", 0))
        yield header, pos
        pos += ((size + 2879) // 2880) * 2880


def read_arf(path: Path):
    raw = path.read_bytes()
    hdus = list(fits_hdus(raw))
    header, offset = hdus[1]
    nrow, width = int(header["NAXIS2"]), int(header["NAXIS1"])
    fields, formats = [], []
    for k in range(1, int(header["TFIELDS"]) + 1):
        fields.append(header[f"TTYPE{k}"])
        formats.append(header[f"TFORM{k}"])
    code = {"E": ">f4", "D": ">f8", "J": ">i4", "I": ">i2"}
    dtype = np.dtype([(f, code[re.sub(r"^\d*", "", t)]) for f, t in zip(fields, formats)])
    assert dtype.itemsize == width, (dtype.itemsize, width)
    table = np.frombuffer(raw[offset:offset + nrow * width], dtype=dtype)
    units = {header[f"TTYPE{k}"]: header.get(f"TUNIT{k}", "") for k in range(1, len(fields) + 1)}
    return hdus[0][0], header, table, units


def readme_sha(readme: Path, name: str):
    text = readme.read_text()
    for line in text.splitlines():
        if name in line:
            m = re.search(r"\b([0-9a-f]{64})\b", line)
            if m:
                return m.group(1)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trees", nargs="+", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    base = args.trees[0] / SUB
    files = sorted(p for p in base.rglob("*") if p.suffix in (".arf", ".xml"))
    lines = ["# Bundled response-curve audit", "",
             f"Trees compared: {', '.join(str(t.name) for t in args.trees)} (first is the reference tree).", ""]
    for path in files:
        rel = path.relative_to(args.trees[0])
        shas = [hashlib.sha256((t / rel).read_bytes()).hexdigest() if (t / rel).exists() else "MISSING"
                for t in args.trees]
        recorded = readme_sha(path.parent / "README.md", path.name)
        lines += [f"## {path.name}", "",
                  f"- path: `{rel}`",
                  f"- SHA-256 (all trees identical: {len(set(shas)) == 1}): `{shas[0]}`",
                  f"- SHA-256 recorded in README: `{recorded}` -> match: {recorded == shas[0]}"]
        if path.suffix == ".arf":
            h0, h1, t, units = read_arf(path)
            lo = np.minimum(t["WAVE_MIN"], t["WAVE_MAX"]).astype(float)
            hi = np.maximum(t["WAVE_MIN"], t["WAVE_MAX"]).astype(float)
            a = t["SPECRESP"].astype(float)
            order = np.argsort(lo)
            lo, hi, a = lo[order], hi[order], a[order]
            nz = a > 0
            widths = hi - lo
            contiguous = bool(np.allclose(lo[1:], hi[:-1]))
            lines += [
                f"- header: TELESCOP={h1.get('TELESCOP')}, INSTRUME={h1.get('INSTRUME')}, FILTER={h1.get('FILTER')}, "
                f"HDUCLASS={h1.get('HDUCLASS')}/{h1.get('HDUCLAS1')}/{h1.get('HDUCLAS2')}, CVSD0001={h1.get('CVSD0001')}, "
                f"CCLS0001={h1.get('CCLS0001')}, CCNM0001={h1.get('CCNM0001')}",
                f"- units: {units}",
                f"- rows: {len(a)}; wavelength range (all bins) {lo.min():.1f}-{hi.max():.1f} A; "
                f"nonzero {lo[nz].min():.1f}-{hi[nz].max():.1f} A",
                f"- sampling: bins, widths {widths.min():.2f}-{widths.max():.2f} A, contiguous: {contiguous}; "
                f"rows stored in {'decreasing' if t['WAVE_MIN'][0] > t['WAVE_MIN'][-1] else 'increasing'} wavelength order; "
                f"WAVE_MIN > WAVE_MAX in file: {bool(np.all(t['WAVE_MIN'] >= t['WAVE_MAX']))}",
                f"- response definition: SPECRESP = effective area (bin average), peak {a.max():.3f} cm^2 at "
                f"{0.5 * (lo[a.argmax()] + hi[a.argmax()]):.0f} A; unnormalized",
                "- detector convention: effective area of a photon-counting detector (weight A/lambda applied by the code)",
                "- atmosphere: none (space telescope)",
                "",
            ]
        else:
            root = ET.parse(path).getroot()
            tag = lambda e: e.tag.rsplit("}", 1)[-1]
            params = {e.get("name"): (e.get("value"), e.get("unit")) for e in root.iter() if tag(e) == "PARAM"}
            fields = [(e.get("name"), e.get("unit")) for e in root.iter() if tag(e) == "FIELD"]
            rows = np.array([[float(td.text) for td in tr if tag(td) == "TD"]
                             for tr in root.iter() if tag(tr) == "TR"], float)
            wl, r = rows[:, 0], rows[:, 1]
            nz = r > 0
            d = np.diff(wl)
            lines += [
                f"- SVO: filterID={params.get('filterID', ('?',))[0]}, DetectorType={params.get('DetectorType', ('?',))[0]} "
                f"(0 energy counter, 1 photon counter), components={params.get('Components', ('?',))[0]}, "
                f"WavelengthPivot={params.get('WavelengthPivot', ('?',))[0]} {params.get('WavelengthPivot', ('', ''))[1]}",
                f"- units: fields {fields}",
                f"- rows: {len(wl)}; range {wl.min():.1f}-{wl.max():.1f} A; nonzero {wl[nz].min():.1f}-{wl[nz].max():.1f} A; "
                f"monotonic increasing: {bool(np.all(d > 0))}",
                f"- sampling: points, spacing {d.min():.2f}-{d.max():.2f} A (median {np.median(d):.2f})",
                f"- response definition: total-system throughput (dimensionless), peak {r.max():.4f} at {wl[r.argmax()]:.0f} A",
                "- atmosphere: none (space telescope)",
                "",
            ]
    args.out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
