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
| `2mass-j/h/ks` | `twomass/twomass-<b>.ecsv` | Cohen, Wheaton & Megeath 2003 via kcorrect/speclite | **photon** | The official IPAC tables (Explanatory Supplement §6.4a, tbl1–3) are already multiplied by λ (energy measure, as the IPAC text and Maíz Apellániz 2014 §2 state). **The bundled copies are not those tables: they equal official ÷ λ.** Checked at 15 wavelengths (2026-12-24): bundled×λ/official is constant to 0.07% (J) and 0.03% (Ks), while bundled/official varies by 24% and 15%. Dividing by λ makes them a per-photon response, so the photon measure applied to them reproduces the official energy measure applied to the official tables. | included (PLEXUS model, IPAC §6.4a) |

Verification performed here:
- Bessell: all five files equal the primary-source transcription of Bessell (1990) Table 2 in
  `test/reference/bessell1990_table2.py` on the same wavelength grid, max |Δ| = 0.0000 (U = UX, B = B, not BX).
  This is an independent check of the redistribution against the paper.
- 2MASS: spot-checked against the official IPAC tables (above). Shapes agree once the λ factor is accounted for.
- SDSS: the airmass-1.3 curves equal speclite's no-atmosphere Doi reference × T₁(λ)^1.3, where T₁ is the SDSS
  published APO one-airmass transparency. Agreement is within 0.14% at 3205–3480 Å and 5380–5430 Å; the steep
  ozone edge below 3200 Å is limited by the 20–25 Å grids. The Doi Table 4 itself has not been compared;
  `scripts/production/compare_response_tables.py --doi-table4` does it when the table is supplied. Replace with the SVO files when network access allows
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
