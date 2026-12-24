# Canonical standard-system responses (SDSS, Bessell, 2MASS)

These curves are **canonical approximations**, not instrument responses. They are used only when a
run selects `generic_filter_policy = "canonical"` (or an explicit `[filter_overrides]` entry names
them). Run metadata labels every row that uses one as `canonical_approximation`.

Team basis: filter-integration sync (2026-09-22) — Dan: "get some generic Sloan filters and Cousins
filters as well as the UVOT filter"; for Johnson–Cousins use "the Bessell realization … as your
generic canonical set"; for SDSS "the original 2.5-metre SDSS set". Near-IR was not discussed beyond
"only at redshift ~10"; 2MASS is added here because 210905A (z ≈ 6.3) and 220101A (z ≈ 4.6) carry
J/H/K rows whose source-frame wavenumbers exceed 3.3 µm⁻¹. Confirm (decision D3 in the release notes).

## Source

The SVO Filter Profile Service and HEASARC are blocked from this build environment (proxy 403,
re-tested 2026-12-23). The files were therefore taken from the **speclite 1.0.0** package
(`speclite/data/filters/*.ecsv`, PyPI, BSD-3, DESI collaboration), which redistributes the published
tables with their citations in the file headers. Bytes are copied unchanged.

| JetFit name | File | Original source | Convention used | Basis for convention | Atmosphere |
|---|---|---|---|---|---|
| `sdss-u/g/r/i/z` | `sdss/sdss2010-<b>.ecsv` | Doi et al. 2010, AJ 139, 1628, Table 4 (2.5 m imager; product of filter and atmosphere columns) | photon | Doi+2010 Table 4 tabulates quantum efficiency × throughput, i.e. a per-photon detection probability (SVO's tag not checked offline) | **included** (airmass 1.3, the SDSS reference definition) |
| `bessell-b/v/r/i` | `bessell/bessell-<B>.ecsv` | Bessell 1990, PASP 102, 1181, Table 2 columns B, V, R, I | energy | Bessell & Murphy 2012 App. A; SVO DetectorType = 0 for Generic/Bessell (`jetfit/core/bessell_convention.py`) | not included (Table 2 B, V, R, I) |
| `bessell-u` | `bessell/bessell-U.ecsv` | Bessell 1990 Table 2 column **UX** | energy | as above | **included** (1.0 airmass at 2.5 km; Bessell §9: UX is for U−B colours). No current observation uses `U`; not mapped by the canonical policy. |
| `2mass-j/h/ks` | `twomass/twomass-<b>.ecsv` | Cohen, Wheaton & Megeath 2003, AJ 126, 1090 (via kcorrect) | **energy** (JetFit sense: already λ-weighted) | Maíz Apellániz 2014, MNRAS 444, 392, §2: "both Bessell (1990b) and Cohen et al. (2003) system response functions are photon-counting, i.e., they are already multiplied by λ … T (not λT) must be used". In JetFit's terms that is the energy measure T/λ², exactly as for Bessell. The header's phrase "photon-counting RSRs" carries the same meaning; it is not JetFit's photon convention. | not re-verified from the primary source |

Verification performed here:
- Bessell: all five files equal the primary-source transcription of Bessell (1990) Table 2 in
  `test/reference/bessell1990_table2.py` on the same wavelength grid, max |Δ| = 0.0000 (U = UX, B = B, not BX).
  This is an independent check of the redistribution against the paper.
- SDSS and 2MASS: **not** checked against the primary tables (unavailable offline); provenance rests on
  the speclite headers and checksums below. Replace with the SVO files when network access allows
  (instructions below); `tests` compare pivot wavelengths with published values to 1%.

## Checksums (SHA-256)

See `sdss/SHA256SUMS`, `bessell/SHA256SUMS`, `twomass/SHA256SUMS`.

## Replacing with SVO originals (optional)

From a machine with web access, download the VOTables
`https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=<ID>` for IDs
`SLOAN/SDSS.u|g|r|i|z`, `Generic/Bessell.B|V|R|I`, `2MASS/2MASS.J|H|Ks`, save them as
`sdss/SLOAN_SDSS.<b>.xml`, `bessell/Generic_Bessell.<B>.xml`, `twomass/2MASS_2MASS.<b>.xml`.
The loader prefers an SVO file when present and cross-checks its DetectorType against the
convention above (a contradiction raises). Check whether the SVO SDSS curves include the
1.3-airmass atmosphere before substituting them; keep the definition the photometry was calibrated to.
