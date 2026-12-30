# Response-curve provenance (2026-09-25 filter-integration audit)

Sections 3 and 19 of the filter-integration task require a documented table
of every response curve's source, convention, and provenance, and forbid
inventing or silently downloading arbitrary curves. This document is that
table, plus exact fetch instructions for the three filter families this
audit could **not** source (network egress in the audit sandbox is blocked
for every science-data host tried -- SVO Filter Profile Service, HEASARC;
confirmed by direct connection test, not assumed). Filling these in requires
no code changes -- `jetfit/core/bandpass.py` already has the loader slots
wired up (see the "2026-09-25 filter-integration audit" block in that file)
and will start returning real curves the moment the files below exist at
the stated paths.

## Provenance table

**Updated 2026-10 (team decision: the response curve's provenance decides the
integration measure).** Every response is now stored exactly as published and
carries a `response_convention` (`Bandpass.response_convention`), which picks
the band-averaging measure m(lambda):

* `photon` -- the values are a photon-counting response (effective area or
  throughput of a photon counter): m = R / lambda. Band mean
  <F_nu> = int F_nu R dlambda/lambda / int R dlambda/lambda.
* `energy` -- the values are an energy-counter response (e.g. Bessell 1990;
  SVO `DetectorType = 0`): m = T / lambda^2, i.e. a frequency-uniform average
  int F_nu T dnu / int T dnu, which is Trotter (2011) Eq. 3.47's form.
  Algebraically identical to the photon measure on T / lambda; the curve is
  no longer divided by lambda at load time.
* `unknown` -- an SVO file without a `DetectorType` tag. It loads (so it can
  be inspected) but refuses to integrate, and `MCMCModels` raises at
  construction if such a band is observed with integration enabled.

| Filter family | Source | Quantity represented | Convention (measure) | How the loader encodes it | Status |
|---|---|---|---|---|---|
| Swift/UVOT V, B, U, UVW1, UVM2, UVW2 | Bundled CALDB `.arf` files in `jetfit/resources/filters/swift_uvot/` (`SPECRESP`; filenames encode CALDB version, e.g. `swuvv_20041120v104.arf`) | Effective area (cm^2) of a photon-counting detector, bin-averaged over contiguous 10 A bins (`WAVE_MIN`/`WAVE_MAX`, energy order) | `photon` (R dlambda/lambda) | `Bandpass.from_ogip_arf` sets `response_convention="photon"`, basis "OGIP ARF SPECRESP: photon-counting effective area"; `tabulation="bins"` (every bin, edges included, owns its full width) | Present; honoured; SHA-256 verified 2026-09-25 |
| Swift/UVOT White | **Not present; not in any observation file** | Effective area (by analogy with the other six) | `photon` once sourced | Same loader; candidate CALDB file `swuwh_20041120v104.arf` registered in `_UVOT_WHITE_FILES` | Missing (not needed by current data) |
| HST/WFC3 F775W, F125W | Bundled SVO FPS VOTables in `jetfit/resources/filters/hst_wfc3/` | System throughput | `photon` -- from the file's own `DetectorType = 1` ("Photon counter") | `Bandpass.from_svo_votable` reads the tag; `tabulation="points"`; pivots match SVO `WavelengthPivot` to ~5e-9 | Present; honoured; SHA-256 verified |
| SDSS u, g, r, i, z | **Not present** | SVO FPS serves the SDSS 2.5m *total system response* (said to include ~1.3 airmasses of atmosphere -- **verify on the SVO page when fetched**) | **Unknown until the file is fetched**: the loader follows the file's `DetectorType` tag; with no tag the band is `unknown` and refuses to integrate | `from_svo_votable(path, name)` with `response_convention=None` (follow the tag) | Missing; convention not established |
| Bessell (1990) UBVRI | **Not present** | Bessell (1990), PASP 102, 1181, Table 2, peak-normalized passbands. The paper never states photon- vs energy-counting. Energy-counter reading supported by Maiz Apellaniz (2014) MNRAS 444, 392; Bessell & Murphy (2012) PASP 124, 140, Eq. A9; and SVO's tag `DetectorType = 0` on Generic/Bessell.* | `energy` (T dlambda/lambda^2) | `get_bandpass` loads with `response_convention="energy"`; `from_svo_votable` raises if the file's tag contradicts it (`jetfit/core/bessell_convention.py` documents the equivalence) | Missing (not needed by current data) |
| Generic labels (`g`, `r`, `R`, `Ic`, `J`, `i`, ...) | Observation files record no instrument | Unknown | None -- no curve is assigned | `get_bandpass` returns `None`; rows stay monochromatic | Provenance gap (decision for the team, not a technicality) |

## Bessell U and B: which Table 2 column you get

Bessell (1990) Table 2 has **six** columns: UX, BX, B, V, R, I. Per Sec. 9:
"UX and BX should be used for computing standard (U-B) colors. B, V, R, and I
should be used for the other colors and magnitudes. The extinction should be
removed from the UX response before matching with instrumental U passbands."
UX and BX include atmospheric extinction (1.0 air mass at 2.5 km, Hayes &
Latham 1975 formulae, Sec. 6).

* SVO's `Generic/Bessell.U` **is UX** -- its 25 tabulated values match
  Table 2's UX column exactly (e.g. 3050 A = 0.016, 3700 A = 1.000,
  4150 A = 0.019). So `bessell-u` includes one air mass of atmosphere. For
  above-atmosphere synthetic photometry of an afterglow compared against
  *standard* U magnitudes, that is Bessell's intended use; for comparison
  with instrumental or zero-air-mass-corrected U, the paper says to remove
  the extinction first. **Decide which you need before fitting U data.**
* Confirm whether SVO's `Generic/Bessell.B` is B or BX: at 3800 A, B = 0.134
  and BX = 0.120; at 4000 A, B = 0.920 and BX = 0.875.

## Exact fetch instructions

All three missing families are served, free and without login, by the
**SVO Filter Profile Service** (`http://svo2.cab.inta-csic.es/theory/fps/`),
the same archive the two HST curves already in this repo came from (confirmed
reachable via a summarizing web fetch during this audit; NOT reachable from
the audit sandbox's shell/download tools -- fetch these from a machine with
normal internet access, e.g. your own laptop, not this repo's CI/sandbox).

For each filter, download the VOTable **with its metadata** from:

```
http://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=<SVO_ID>
```

Use this form (not `getdata.php`): the loader reads the `DetectorType` PARAM
("0: Energy counter, 1: Photon counter") from the file to decide the
integration measure, and verifies it against the family's expected
convention where one is documented (Bessell). A file without the PARAM loads
as `unknown` and will not integrate.
This form was confirmed to include that PARAM for `Generic/Bessell.U`; the
bundled HST files have the same structure.

| Local filename (exact -- must match `jetfit/core/bandpass.py`'s `_SDSS_FILES`/`_BESSELL_FILES`) | Save under | SVO filter ID |
|---|---|---|
| `SLOAN_SDSS.u.xml` | `jetfit/resources/filters/sdss/` | `SLOAN/SDSS.u` |
| `SLOAN_SDSS.g.xml` | `jetfit/resources/filters/sdss/` | `SLOAN/SDSS.g` |
| `SLOAN_SDSS.r.xml` | `jetfit/resources/filters/sdss/` | `SLOAN/SDSS.r` |
| `SLOAN_SDSS.i.xml` | `jetfit/resources/filters/sdss/` | `SLOAN/SDSS.i` |
| `SLOAN_SDSS.z.xml` | `jetfit/resources/filters/sdss/` | `SLOAN/SDSS.z` |
| `Generic_Bessell.U.xml` | `jetfit/resources/filters/bessell/` | `Generic/Bessell.U` |
| `Generic_Bessell.B.xml` | `jetfit/resources/filters/bessell/` | `Generic/Bessell.B` |
| `Generic_Bessell.V.xml` | `jetfit/resources/filters/bessell/` | `Generic/Bessell.V` |
| `Generic_Bessell.R.xml` | `jetfit/resources/filters/bessell/` | `Generic/Bessell.R` |
| `Generic_Bessell.I.xml` | `jetfit/resources/filters/bessell/` | `Generic/Bessell.I` |

e.g. the SDSS u-band download URL is
`http://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=SLOAN/SDSS.u`
-- save the response body as `jetfit/resources/filters/sdss/SLOAN_SDSS.u.xml`.

**Swift UVOT White** is CALDB, not SVO. **No observation file in the
repository contains UVOT White data** (the label `W` in 080319B is a 97 GHz
radio channel), so it is not needed for the current data. If White data are
added: the HEASARC Swift/UVOTA CALDB index (`cif_swift_uvota_20170130`) lists
`swuwh_20041120v104.arf`, "WHITE FILTER SPECTRAL RESPONSE" -- the same
20041120/v104 family as the bundled V, B and U files, and the filename now
registered in `_UVOT_WHITE_FILES`. Check the current index for a newer
`CAL_QUAL=0` file before fetching (not re-checked in this audit), from
`https://heasarc.gsfc.nasa.gov/FTP/caldb/data/swift/uvota/cpf/arf/`, and save
it under `jetfit/resources/filters/swift_uvot/`. If the current file has a
different name, update `_UVOT_WHITE_FILES` to match.

## Which of these the current data actually need

Checked against every observation file in the repository and the July-16
campaign inventory (see `reports/2026_09_25_filter_integration_verification/`):
no data row is labelled `sdss-*`, `bessell-*` or `uvot-white`. Rows labelled
generically (`g`, `r`, `R`, `Ic`, `J`, ...) stay monochromatic, because the
observing instrument is not recorded; downloading SDSS or Bessell curves
changes nothing for them unless the team decides to map generic labels to a
canonical system (a decision, not a technicality -- see the audit report).
The one place real curves are already wired but unused with the repository's
own data: the two 220101A HST points appear as `F775W`/`F125W` in the campaign
inventory but as generic `i`/`J` in `jetfit/resources/grbs/220101A/220101A.csv`.

## After fetching: checklist

1. Drop each file at the exact path/filename above (`get_bandpass` finds it automatically once present).
2. For UVOT White specifically, confirm the registered filename in `_UVOT_WHITE_FILES` is still the current CALDB file.
3. Confirm each loads without error: `python -c "from jetfit.core.bandpass import get_bandpass; print(get_bandpass('sdss-u'))"` (repeat for each new label).
4. Confirm each Bessell/SDSS file's `DetectorType` PARAM is present (the loader raises if a Bessell file is tagged `1`; an untagged SDSS file loads as `unknown` and refuses to integrate until its convention is stated). Open each SVO filter detail page (e.g. `http://svo2.cab.inta-csic.es/theory/fps/index.php?id=SLOAN/SDSS.u`) and confirm the SDSS-airmass and Bessell-photon-counting claims in the table above against what that specific page actually documents -- this audit could only verify them via a summarizing fetch, not a byte-exact read.
5. Extend `test/core/test_sdss_bessell_uvot_white_slots.py` and `test/core/test_bessell_convention.py` to load and validate the real curves (wavelength range, monotonic grid, finite values, no accidental extrapolation -- Section 13) once present, rather than only checking the None-until-present plumbing.
6. Decide whether these new families belong in `available_bandpasses()` (currently unchanged, deliberately -- that function represents labels recognized in *campaign observation files*, not just "any curve we can load"; adding a label there should be a conscious decision, not a side effect of wiring the loader).
