#!/usr/bin/env python3
"""Compare the bundled canonical response curves with their primary tables.

The build environment could not download the primary tables (proxy 403), so
this script runs where they are available. Save them as plain two-column text
(wavelength, response) and run:

  python scripts/production/compare_response_tables.py \
      --twomass-j sec6_4a.tbl1.txt --twomass-h sec6_4a.tbl2.txt --twomass-ks sec6_4a.tbl3.txt \
      --doi-table4 doi2010_table4.txt

Primary sources:
  2MASS  https://www.ipac.caltech.edu/2mass/releases/allsky/doc/sec6_4a.tbl{1,2,3}.html
         (Cohen et al. 2003 RSRs: microns, peak-normalised, already multiplied by lambda)
  SDSS   Doi et al. 2010, AJ 139, 1628, Table 4 (reference response, no atmosphere; CDS
         J/AJ/139/1628) and the SDSS APO atmospheric transparency at one airmass
         (classic.sdss.org/dr7/instruments/imager/filters, fifth column).

What is checked:
  2MASS: bundled(lambda) * lambda, peak-normalised, against the official table on the
         official grid -> max |difference|; and the support (first/last non-zero).
  SDSS:  bundled sdss2010noatm against Doi Table 4 (no atmosphere), and the bundled
         sdss2010 (airmass 1.3) against noatm * T1(lambda)^1.3.
Normalisation never affects a band average (it cancels), so curves are compared
after peak normalisation; shape and support are what matter.

Without arguments it runs the spot checks recorded on 2026-12-24 from the
official IPAC and SDSS web pages (15 IPAC values: 9 J, 6 Ks; 7 SDSS transparency values).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
FILTERS = ROOT / "jetfit" / "resources" / "filters"

# Values copied from the official IPAC tables (2026-12-24, via the web page;
# wavelength in micron -> RSR). Used when the full tables are not supplied.
IPAC_SPOT = {
    "J": {1.105: 0.273603, 1.138: 0.536893, 1.182: 0.790307, 1.236: 0.921873, 1.244: 0.967585,
          1.286: 0.642413, 1.326: 1.0, 1.330: 0.894736, 1.402: 5.21326e-2},
    "Ks": {1.990: 0.190245, 2.089: 0.818135, 2.197: 0.945854, 2.213: 0.987926, 2.272: 0.968068,
           2.311: 0.348239},
}
# SDSS one-airmass APO transparency (classic.sdss.org filter tables, column 5).
SDSS_T1 = {"u": {3205: 0.4300, 3305: 0.5189, 3405: 0.5669, 3480: 0.5959},
           "r": {5380: 0.8869, 5405: 0.8877, 5430: 0.8885}}


def load_ecsv(path):
    t = Table.read(path, format="ascii.ecsv")
    return np.asarray(t["wavelength"], float), np.asarray(t["response"], float)


def load_text(path):
    data = np.loadtxt(path)
    return data[:, 0], data[:, 1]


def twomass_full(band, table_path):
    w_b, r_b = load_ecsv(FILTERS / "twomass" / f"twomass-{band}.ecsv")
    w_o, r_o = load_text(table_path)          # microns
    energy = r_b * w_b
    energy /= energy.max()
    official = r_o / r_o.max()
    on_grid = np.interp(w_o * 1e4, w_b, energy, left=0.0, right=0.0)
    nz_b = w_b[r_b > 0]
    nz_o = w_o[r_o > 0] * 1e4
    return {"max_abs_diff": float(np.max(np.abs(on_grid - official))),
            "support_bundled_A": (float(nz_b[0]), float(nz_b[-1])),
            "support_official_A": (float(nz_o[0]), float(nz_o[-1]))}


def twomass_spot():
    out = {}
    for band, values in IPAC_SPOT.items():
        w_b, r_b = load_ecsv(FILTERS / "twomass" / f"twomass-{band}.ecsv")
        lam = np.array(sorted(values))
        bundled = np.interp(lam * 1e4, w_b, r_b)
        official = np.array([values[x] for x in lam])
        ratio_photon = bundled / official              # constant if bundled == official
        ratio_energy = bundled * lam / official        # constant if bundled == official / lambda
        out[band] = {"spread_if_same_table": float(np.ptp(ratio_photon) / ratio_photon.mean()),
                     "spread_if_divided_by_lambda": float(np.ptp(ratio_energy) / ratio_energy.mean())}
    return out


def sdss_atmosphere_spot():
    out = {}
    for band, values in SDSS_T1.items():
        w_a, r_a = load_ecsv(FILTERS / "sdss" / f"sdss2010-{band}.ecsv")
        noatm = FILTERS / "sdss" / f"sdss2010noatm-{band}.ecsv"
        if not noatm.exists():
            import speclite
            noatm = Path(speclite.__file__).parent / "data" / "filters" / f"sdss2010noatm-{band}.ecsv"
        w_n, r_n = load_ecsv(noatm)
        dev = [np.interp(lam, w_a, r_a) / np.interp(lam, w_n, r_n) / t1 ** 1.3 - 1.0
               for lam, t1 in values.items()]
        out[band] = float(np.max(np.abs(dev)))
    return out


def main():
    ap = argparse.ArgumentParser()
    for b in ("j", "h", "ks"):
        ap.add_argument(f"--twomass-{b}", type=Path)
    ap.add_argument("--doi-table4", type=Path, help="Doi+2010 Table 4: wavelength u g r i z (no atmosphere)")
    args = ap.parse_args()
    ok = True
    spot = twomass_spot()
    for band, r in spot.items():
        print(f"2MASS {band} spot check: ratio spread if bundled were the official table "
              f"{r['spread_if_same_table']:.1%}; if bundled = official/lambda {r['spread_if_divided_by_lambda']:.2%}")
        ok &= r["spread_if_divided_by_lambda"] < 0.01
    for band, dev in sdss_atmosphere_spot().items():
        print(f"SDSS {band}: bundled airmass-1.3 / no-atmosphere vs T1^1.3, max |dev| {dev:.2%}")
        ok &= dev < 0.005
    for b, path in (("J", args.twomass_j), ("H", args.twomass_h), ("Ks", args.twomass_ks)):
        if path:
            r = twomass_full(b, path)
            print(f"2MASS {b} full table: max |Δ| {r['max_abs_diff']:.4f}, support bundled "
                  f"{r['support_bundled_A']} vs official {r['support_official_A']}")
            ok &= r["max_abs_diff"] < 0.01
    if args.doi_table4:
        data = np.loadtxt(args.doi_table4)
        import speclite
        sdir = Path(speclite.__file__).parent / "data" / "filters"
        for i, band in enumerate("ugriz", start=1):
            w_n, r_n = load_ecsv(sdir / f"sdss2010noatm-{band}.ecsv")
            ref = data[:, i] / data[:, i].max()
            mine = np.interp(data[:, 0], w_n, r_n / r_n.max(), left=0, right=0)
            d = float(np.max(np.abs(mine - ref)))
            print(f"SDSS {band} vs Doi Table 4: max |Δ| {d:.4f}")
            ok &= d < 0.01
    print("RESULT:", "consistent" if ok else "INCONSISTENT")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
