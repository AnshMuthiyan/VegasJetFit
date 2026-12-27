# Filter Integration and Absorption Model: Technical Note and Forensic Validation

2026-09-25. Branch `jonathan-mac-version`, compared against the uploaded tree.

This note consolidates:
- `FILTER_INTEGRATION_AUDIT_REPORT.md` (the implementation round);
- `FORENSIC_VALIDATION_REPORT.md` (the forensic pass);
- the forensic outputs in `forensic/` (this folder).

Where these disagree, this note and the forensic report take precedence.

**Evidence tags.** Every substantive statement carries one of:

| tag | meaning |
|---|---|
| **[R]** | direct repository inspection |
| **[T]** | executed numerical test |
| **[I]** | independent reference calculation |
| **[S]** | source document (Trotter 2011 thesis; Bessell 1990; other literature, cited) |
| **[M]** | project or meeting statement (2026-09-22 sync transcript; team documents) |
| **[Inf]** | inference: not established, shown for reasoning only |

---

## 1. Purpose and scope

### Objective

The objective is to model photometry as the photon-weighted mean of the model spectrum through each filter's actual response, rather than at one "central" frequency. This matters where spectral structure lies inside a band.

The 2026-09-22 sync set the rule [M]: "if a filter function crosses 3.3 inverse microns, we're going to want to integrate it … If it's all on the lower side, then we won't." The same meeting set a numerical-accuracy target of "a 10th of a percent or something" [M].

Trotter's thesis argues independently that filter integration is required near the UV bump, the damped Lyα absorber, the Lyα forest and the Lyman limit (§3.5.1.3, p. 150) [S].

### Scope of the implementation

- Bands are integrated only when they carry a bundled, verified response: six Swift/UVOT CALDB ARFs and two HST/WFC3 SVO curves [R].
- Generic labels (B, V, R, I, g, r, i, z, J, H, K, …) stay monochromatic [R]. This follows the team decision of 2026-09-13 [M].
- Integration is off by default [R].

### Purpose of the forensic audit

The audit asked whether the headline results are scientifically established or depend on stand-in packages, incomplete curves, or a reference that is not independent.

### Implementation correctness vs open conventions

This note keeps two things separate:

1. **Implementation correctness.** Does the code compute what its documented equations say? That is mostly established here.
2. **Scientific conventions.** Which equations the project intends. Four of these are open (§19).

## 2. Repository architecture

### Modules

| module | responsibility | basis |
|---|---|---|
| `jetfit/core/bandpass.py` | `Bandpass` (wavelength grid, response, `tabulation` "points" or "bins"); loaders `from_ogip_arf` (UVOT) and `from_svo_votable` (HST, with SDSS/Bessell slots that follow the SVO `DetectorType` tag); `photon_quadrature`, `photon_cells`, `quantile_nodes`, `refine_photon_cells`; `requires_bandpass_integration` (3.3 criterion); `get_bandpass` (cached); `response_source` | [R] |
| `jetfit/core/bessell_convention.py` | λR(λ) → R(λ) conversion for energy-counter curves | [R] |
| `jetfit/core/hydrogen_absorption.py` | `hydrogen_transmission` dispatch; `inoue2014_igm_transmission`; `trotter2011_igm_filter_transmission`; `trotter2011_host_hi_transmission` (Eq. 3.39 DLA + Lyman limit); `hydrogen_step_wavelengths` | [R] |
| `jetfit/models/trotter_lyman_alpha.py` | `calculate_igm_transmission` (Eq. 3.46); `filter_igm_parameters` (reads `z_f_<f>`, `delta_z_f_<f>`, `delta_igm_<f>` from the configuration); `TrotterIGMPrior` (Eq. 3.45) | [R] |
| `jetfit/mcmc/trotter_extinction.py` | `trotter_source_attenuation` (source-frame dust; unity outside 0.3 < x < 10.97 µm⁻¹); `TROTTER_X_MIN/MAX_INV_MICRON` | [R] |
| `jetfit/mcmc/mcmc.py` | `MCMCModels.model` → `model_bandpasses` → `integrate_spectral_bandpass`; `_node_extinction`; `model_extinction` (monochromatic rows, host term, MW); `log_likelihood_fn` | [R] |
| `jetfit/ampy.py` | builds `MCMCModels` with CCM89 and the precomputed MW extinction | [R] |
| `jetfit/run.py` | CLI (`--bandpass-integration none\|verified`, `--bandpass-nodes`); `best_fit.json` provenance | [R] |
| `jetfit/core/input.py` | `Observation`, including the `extinguishable` mask (CCM frequency range) | [R] |

### Data flow for an integrated row [R]

1. `afterglow = afg_model(**params['model'])`.
2. `modeled = afterglow.model(obs)`: monochromatic, at the CSV frequency.
3. `model_bandpasses`: for each band with `get_bandpass(band)` not None (and, in selective mode, crossing 3.3), replace the rows with `integrate_spectral_bandpass(afterglow, band, times, params)`. Source dust, H I and MW are all applied **inside** that sum.
4. `model_extinction(..., skip_mask=integrated)`: source dust, gas and MW for the monochromatic rows only. The host term is added to its host-group rows. Integrated rows are skipped for attenuation.
5. `log_likelihood_fn`: calibration offsets, slop, χ².

### Inventory and tests

- **Observation/filter inventory** [R]:
  - campaign inventory `reports/2026_09_10_trotter_extinction_review/filter_integration_inventory.csv`: 138 pairs, 15 events;
  - observation files `jetfit/resources/grbs/<event>/<event>.csv` with `parameters.toml` (z): 167 pairs, 18 events.
- **Relevant tests** [R]:
  - `test/core/test_bandpass.py`, `test_hydrogen_absorption*.py`, `test_extinction*.py`;
  - 14 standalone verification scripts in `test/core/`;
  - `test/mcmc/test_bandpass_{numerics,provenance,selective_integration}.py`;
  - `test/reference/` (dense and independent references).

## 3. Mathematical conventions

### Spectrum representation [R]

- `spectral_flux(t, ν)` returns F_ν in mJy at observer-frame ν in Hz.
- Response grids are in Å.
- Rest-frame wavenumber: x = (1+z)·10⁴/λ_obs[Å] µm⁻¹. Source dust uses x.
- H I models use observed λ with their own (1+z) thresholds. MW dust uses the observed x = 10⁴/λ.

### Photon-counting response [R, with derivation]

For a photon-counting detector with ordinary response R(λ) (effective area or throughput):

$$ C \propto \int F_\lambda(\lambda)\,R(\lambda)\,\frac{\lambda}{hc}\,d\lambda, \qquad F_\lambda = F_\nu\,\frac{c}{\lambda^2} $$

$$ \Rightarrow\; C \propto \frac{1}{h}\int F_\nu(\lambda)\,R(\lambda)\,\frac{d\lambda}{\lambda}. $$

The AB-equivalent band flux is the constant F_ν that would give the same count rate:

$$ \langle F_\nu\rangle = \frac{\int F_\nu R\,d\lambda/\lambda}{\int R\,d\lambda/\lambda}. $$

The factors 1/h and c cancel in this ratio, as does the absolute normalization of R. That is why arbitrary-unit curves are acceptable.

Implemented discretely:
- weights w_i ∝ R_i Δλ_i/λ_i, normalized so Σw_i = 1;
- ⟨F_ν⟩ = Σ F_ν(c/λ_i)·T_src((1+z)/λ_i)·T_HI(λ_i)·T_MW(1/λ_i)·w_i.

### Response convention [R, S]

The 1/λ in the weight belongs to the photon-counting relation. It is correct for an **ordinary** R(λ): the UVOT `SPECRESP` effective areas, and HST SVO curves tagged `DetectorType = 1`.

A curve published as an **energy counter** (SVO `DetectorType = 0`, e.g. `Generic/Bessell.*`) already contains an extra factor of λ (λR). It must be divided by λ once before weighting. Otherwise one power of λ is lost and the result is an energy-weighted average.

Applying the division to an ordinary curve would double-count the photon weighting (weights ∝ R dλ/λ²). The loader follows each file's `DetectorType` tag and raises if an explicit argument contradicts it [R].

### Relation to Trotter Eq. 3.47 [S]

Trotter's Eq. 3.47 (§3.5.2, p. 154) instead sums F_ν(ν_k) f_n(ν_k) on a grid evenly spaced in linear ν. That is ⟨F_ν⟩ = ∫F_ν f dν / ∫f dν.

For f = R this differs from the photon-counting mean by a factor 1/ν in the weight. Measured: −0.1% to −1.5% without dust, −7.9% to +5.8% with 090424's dust, on the real UV pairs [T, I] (`forensic/leak_and_weighting.md`).

If f were an energy-counter curve (∝ λR), Eq. 3.47 would reduce to the photon-counting mean [Inf]. The thesis does not state which kind of curve was used.

**Open: Decision 1.**

## 4. Response-function provenance

### Classification of responses [R]

| category | responses |
|---|---|
| **actual instrument response** | Swift/UVOT ×6, HST/WFC3 ×2 (bundled, used) |
| **canonical system response** | SDSS ugriz and Bessell UBVRI loader slots (files **unavailable**; they would be used only for labels explicitly named `sdss-*` or `bessell-*`, and no data row has such a label) |
| **approximation** | monochromatic evaluation at the catalogue frequency, for every generic label |
| **unavailable** | UVOT White (candidate CALDB file `swuwh_20041120v104.arf`; not in any data), SDSS, Bessell, any near-IR (2MASS or other) curve. **No 2MASS curve is used anywhere.** |

### Bundled files

Audited from their bytes with the standard library, independent of astropy (`forensic/response_files.md`) [T]. All are space instruments, so no atmosphere. For all 8 files the SHA-256 is identical across the repository, the upload and the tested copies, and equals the value in the README next to it.

| file | source | instrument/system | units | detector convention | response definition, normalization | range (nonzero) |
|---|---|---|---|---|---|---|
| `swuvv_20041120v104.arf` | HEASARC Swift/UVOTA CALDB (README: latest `CAL_QUAL = 0`, index of 2026-09-13) | Swift/UVOT V | WAVE Å, SPECRESP cm² | effective area, ordinary R | bin average over contiguous 10 Å bins; unnormalized; peak 22.3 cm² | 2215–7005 Å |
| `swubb_20041120v104.arf` | same | UVOT B | same | same | peak 36.7 cm² | 1895–7005 Å |
| `swuuu_20041120v104.arf` | same | UVOT U | same | same | peak 49.6 cm² | 2835–4885 Å |
| `swuw1_20041120v106.arf` | same | UVOT UVW1 | same | same | peak 22.3 cm² | 1605–6965 Å |
| `swum2_20041120v105.arf` | same | UVOT UVM2 | same | same | peak 20.5 cm² | 1595–4575 Å (0.008 cm² in the first bin) |
| `swuw2_20041120v105.arf` | same | UVOT UVW2 | same | same | peak 26.8 cm² | 1595–8005 Å (**1.009 cm² at 1595–1605 Å, 0.0079 cm² at 8000 Å: truncated by the file grid on both sides**) |
| `HST_WFC3_UVIS2_F775W.xml` | SVO FPS `HST/WFC3_UVIS2.F775W` (retrieved 2026-09-13) | HST/WFC3 | Å, dimensionless | `DetectorType = 1` (photon) | total-system throughput, peak 0.2306; points (2,168; spacing down to 0.0005 Å) | 6728–8698 Å |
| `HST_WFC3_IR_F125W.xml` | SVO FPS `HST/WFC3_IR.F125W` | HST/WFC3 | Å, dimensionless | `DetectorType = 1` | throughput, peak 0.5503; 1,098 points | 10640–14390 Å |

Further file facts:
- **ARF header** [R]: TELESCOP = SWIFT, INSTRUME = UVOTA, HDUCLASS = OGIP/RESPONSE/SPECRESP, CVSD0001 = 2004-11-20.
- **Row order** [R]: the ARF rows are stored in energy order (WAVE_MIN > WAVE_MAX in the file). Both loaders order them explicitly.
- **HST pivots** [T]: they match the SVO `WavelengthPivot` values (7648.31 Å and 12486.07 Å) to about 5×10⁻⁹.
- **HST instrument assignment** [R]: supported by Zhu et al. (2023), per `hst_wfc3/README.md`.

### Generic-label provenance [R]

Instrument provenance for the 88 generic-label campaign pairs (110 in the observation files) was searched across:
- all repository files;
- the 216-commit git history, including deleted data folders;
- your local checkout, including ignored files.

**It was not found.** No current or historical CSV has an Instrument or Telescope column.

Partial metadata, none of it exposed by any loader:
- 080319B `parameters.toml` names literature sources per calibration group ("PANDEY 2009", "NATURE 2008", "BLOOM 2009").
- 111228A annotates offsets with calibration catalogues ("USNO B1", "2MASS"). That is a photometric system, not an instrument.
- 220101A contains HST-labelled copies of two points, excluded from the fit (§6).

Nothing was converted.

## 5. Bessell convention audit

### What Bessell (1990) establishes [S]

Bessell 1990, PASP 102, 1181, read in full.
- Table 2, "Normalized standard passbands", in nm, each normalized to a peak of 1.0.
- Construction: filter transmission × the 1P21 photomultiplier "response"/"sensitivity" (Young 1963), × one airmass of atmosphere for UX and BX.
- The paper **does not state** photon- vs energy-counting and never writes its synthetic-photometry integral.
- Sec. 9: UX and BX are for (U−B) colors, and extinction should be removed from UX before matching instrumental U.

### What required later sources [S]

- **Maíz Apellániz (2014),** MNRAS 444, 392, §2, verbatim: "both Bessell (1990b) and Cohen et al. (2003) system response functions are photon-counting, i.e., they are already multiplied by λ and renormalized".
- **Bessell & Murphy (2012),** PASP 124, 140, App. A, Eq. A9: S′(λ) = R(λ)η(λ)λ = S(λ)λ.
- **SVO** serves `Generic/Bessell.*` with `DetectorType = 0` ("Energy counter"). Only the U page's tag was retrieved.
- **Terminology.** Maíz Apellániz calls these curves "photon-counting … already multiplied by λ"; SVO and Bessell & Murphy call the same thing an energy counter. The mathematics agrees: tabulated B(λ) ∝ λ·R_true(λ).
- **Still open:** whether the 1P21 "sensitivity" is per watt (which would make the λ factor physical) is not stated in the 1990 paper.

### Loader handling [R, T]

- `from_svo_votable(..., already_lambda_weighted=True)` divides by λ (`bessell_convention.py`) and cross-checks the file's `DetectorType` tag.
- `test_bessell_convention.py`: 17/17.
- **Table 2 transcription** [T, I]: checked against the PDF, all 138 values. UX equals SVO `Generic/Bessell.U` at 25 of 25 points.
- **Consistency:** dividing λR by λ gives the ordinary R that the photon-counting weight R dλ/λ expects (§3). So the λ is removed exactly once.
- **Status:** no Bessell file is present, so this path is inert. 5 checks in `test_bessell_table2_primary_source` are **not executed**.

## 6. Filter inventory and the 3.3 µm⁻¹ criterion

### Formula and threshold

- Formula [R]: x = (1+z)/λ_obs[µm]. A band's response lies at x ≥ 3.3 for λ_obs < (1+z)/3.3 µm.
- The threshold is the meeting's value [M]: "Anything at a higher frequency, you got the UV bump in the Lyman alpha forest and the Lyman limit."
- Independent recomputation of x_nominal and λ₃.₃ for all 138 campaign rows and 167 observation-file rows: **0 mismatches** [T] (`forensic/crossing_definitions_summary.json`).

### How "crossing" is determined now [R]

`requires_bandpass_integration` returns true if **any** tabulated node with nonzero photon weight has x ≥ 3.3. An optional weighted-fraction threshold defaults to 0. It is used only in selective mode, which is off by default.

### Unresolved definition

Consequences for the 44 campaign pairs that have a bundled response [T, I]:

| definition | pairs that integrate |
|---|---:|
| any nonzero response | 44 |
| response ≥ 10⁻³ of peak | 42 |
| response ≥ 10⁻² of peak | 40 |
| photon-weight fraction beyond 3.3 ≥ 10⁻³ | 41 |
| same, ≥ 10⁻² | 40 |
| same, ≥ 0.5 | 39 |

The pairs that change are 050525A V, 090424 V, and 221009A B and V. Switching these to monochromatic changes their model flux by +0.4% to +1.6%.

### UVOT B/V faint wings [T]

| band | edge of nonzero response | edge at ≥ 10⁻³ of peak | edge at ≥ 10⁻² of peak |
|---|---:|---:|---:|
| B | 1900 Å | 3590 Å | 3700 Å |
| V | 2220 Å | 3730 Å | 4940 Å |

So under the any-support definition, B and V "cross" at every redshift in the data. Example: 090424 V has a weighted fraction beyond 3.3 of 6.0×10⁻⁴.

### Near-IR [R, M]

- No J, H or K curve exists, so J/H/K stay monochromatic.
- Nominal thresholds: J (1.2337 µm) z ≥ 3.07; H z ≥ 4.44; K z ≥ 6.27.
- The transcript records Dan saying "I don't think we have to ever worry about near infrared unless it's redshift ten or something" [M]. That is not reconciled with the literal rule here.

### 220101A correction [R]

- `jetfit/resources/grbs/220101A/220101A.csv` has the two HST measurements twice: as `F775W`/`F125W` with `Include = 0`, and as `i`/`J` with `Include = 1`, with the same time and value.
- So the included copies are generic and fit monochromatically.
- (`RESPONSE_CURVE_PROVENANCE.md` states only the second half of this and should be read with this correction.)

## 7. Numerical integration algorithm

**Defaults.** These are confirmed in a clean-environment process [T, R]. The integration settings below apply only when integration is enabled.

| setting | default | legacy value (reproduces upload) |
|---|---|---|
| integration | off (`'none'`) | same |
| `bandpass_nodes` | 16 | same |
| attenuation refinement (`JETFIT_BANDPASS_REFINE`) | on: ln T tolerance 0.1, 8 subdivisions | `0` |
| interpolation (`JETFIT_BANDPASS_INTERPOLATION`) | `cubic` | `linear` |
| node placement (`JETFIT_BANDPASS_NODE_PLACEMENT`) | `transmitted` | `response` |
| ARF edge bins (`JETFIT_BANDPASS_ARF_EDGES`) | `full` | `half` |
| selective mode | off (threshold 3.3) | same |

**Steps of `integrate_spectral_bandpass`** [R]:

1. **Response weighting and edge bins.** `photon_quadrature(None)` gives nodes λ_i and w_i ∝ R_i Δλ_i/λ_i (zero-weight nodes trimmed, Σw = 1).
   - Interior cells extend halfway to each neighbour.
   - ARF edge bins (`tabulation = "bins"`) have full width.
   - Point-sampled curves have half-width end cells.
2. **Attenuation refinement.** Cells are split into 8 when either condition holds:
   - a known step lies inside the cell: Trotter dust domain edges (1+z)·10⁴/{10.97, 0.3}, CCM x-range edges, Inoue Lyman-series red edges, the Trotter forest edge and Lyman limit, or the host Lyα centre;
   - |Δ ln T| > 0.1 across the cell, or exactly one edge is dark.

   Breakpoints inside a cell are cut exactly. Sub-weights share the cell weight in proportion to ∫dλ/λ, so the normalization is exact.
3. **Attenuation.** T = T_src·T_HI·T_MW is evaluated at every (refined) node.
4. **Sharp-feature path.** If `bandpass_nodes` is None or `getattr(afterglow, 'sharp', False)`, the spectrum is evaluated at every node.
5. **Node placement.** Otherwise, 16 nodes at quantiles of w·T (`transmitted`), falling back to response quantiles when ΣwT = 0; plus both end nodes. The spectrum is evaluated there and must be positive; otherwise a `ValueError` is raised, and `model()` turns that into NaN, i.e. likelihood −∞.
6. **Interpolation.** ln F vs ln λ via `scipy.interpolate.CubicSpline` (not-a-knot), or linear below 4 samples.
7. **Result.** Σ F·T·w, which is already normalized.

**Caching** [R]:
- `get_bandpass` is `lru_cache`d, so `JETFIT_BANDPASS_ARF_EDGES` takes effect only on the first load in a process.
- Quadrature, refinement and nodes are recomputed on every call.

**Legacy path** [T]: with the four legacy variables, results equal the upload **bit-for-bit**: 408 probe configurations, and 090424 fluxes and log-likelihoods for 10 posterior samples.

## 8. Numerical convergence audit

### Earlier results, reproduced on the uploaded tree [T, I]

`forensic/worst_cases.md`. Spectrum: a hard-kinked turnover, F_ν ∝ ν^2.5 below the peak and ν^−0.75 above. Error = uploaded production / dense reference − 1.

| case | error |
|---|---:|
| synthetic UVOT-White-like band (1600–8000 Å), 3 nodes | −7.02% |
| same, 4 / 5 / 6 nodes | −5.57% / −4.62% / −3.95% |
| same, 16 nodes | −1.488% |
| UVW1, 16 nodes | −0.665% |

The earlier audit's "truth" (the same code at full resolution) agreed with the dense reference to ≤ 0.014%. So those numbers were properties of the uploaded integrator, not audit errors.

### Why "0 of 10,852 above 0.1%" was overstated [R, T]

The convergence harness (`scripts/audit_bandpass_convergence.py`) gave every sharply broken spectrum `sharp = True`. That routes it to full-resolution evaluation. The earlier hard-kink case, which is **not** flagged, was not in the study.

How the upload's 1,776 failures break down by mechanism:

| mechanism | cases fixed |
|---|---:|
| declared-sharp routing | 395 |
| refinement together with full-width edges | 1,151 |
| cubic interpolation | 215 |
| node placement by transmitted weight | 15 |

### Corrected result [T, I]

`forensic/restored_kinked_sweep.md`: undeclared kinked spectra, 60 break positions × 4 spectra × 9 bands, 16 nodes, clean environment.
- Real curves: **204 of 1,920** cases above 0.1%, maximum **0.764%** (UVW1). The upload has 216 of 1,920.
- Cubic can be worse than linear here: UVOT-V worst case 0.652% new vs 0.059% upload.

### Scope that remains supported [T, I]

- Smooth GS02 spectra and declared-sharp spectra: 0 of 10,852 cases above 0.1%; maximum 3.3×10⁻⁴.
- The reference's own 16→32 self-check: ≤ 2.3×10⁻⁴ for T ≥ 10⁻⁴; 2.8×10⁻³ for T < 10⁻⁴, which is **not certified**.

### Production relevance [T]

- **Smoothness of current models** [R, T, Inf]:
  - `boosted` declares `sharp = True` [R];
  - SpectralFluxModel-based models call the smooth `evaluate` [R];
  - VegasAfterglow-based models use the engine's spectrum, described as smooth in a code comment [R].
- **090424** (real engine, 10 posterior samples): default 16-node vs full-curve max |ΔF/F| = **6.5×10⁻⁷**; |ΔlnL| ≤ 2.5×10⁻⁶. Upload 16-node: 2.1×10⁻⁴ and 1.9×10⁻³.
- **The 52 real event/band pairs** (power law, 090424 dust, with and without Inoue IGM): upload up to **2.04%** (140506A UVW2); new ≤ **0.0013%** (`forensic/dataset_old_vs_new.md`).
- **Current data:** all 331 included data points with a bundled response have T ≥ 0.068. Median σ/F = 0.183, minimum 0.027. The implied maximum residual shift at T ≥ 10⁻² is ≤ 0.018σ.
- **Not extrapolated** beyond these observations. `jetsimpy` spectra were not examined because the package is unavailable.

## 9. Sharp-feature detection audit

**Finding** [R]: the production code provides **no guarantee** that non-smooth spectral features are detected.

- **The only mechanism is self-declaration.** `integrate_spectral_bandpass` routes a spectrum to full-resolution evaluation only if the afterglow object has `sharp = True`. Nothing inspects the spectrum itself.
- **Coverage today:** one model class (`boosted`) sets it [R]. Whether every other model is smooth enough is established only for the cases tested: SpectralFluxModel (analytic), and VegasAfterglow on 090424 [T].
- **A detector was tried and rejected.** In the implementation round, an indicator comparing cubic and linear interpolants was tried as an automatic fallback. It missed kinked cases with 0.19% error [T; executed experiment, script not in the repository], so it was not adopted.
- **Size of the risk:** a kinked spectrum that is not declared can be integrated with errors up to about 0.76% on the real curves (§8) [T].

**Classification: remaining technical risk.**

## 10. Hydrogen / IGM audit

### Uploaded implementation [R, T]

In `trotter2011_igm_filter_transmission`, if any wavelength of the evaluated array lies in [911.8(1+z), 1215.67(1+z)), the per-filter T_f (Eq. 3.46) multiplies **all** wavelengths. The source Lyman limit is a hard zero blueward of 911.8(1+z).

### Modified implementation [R]

T_f multiplies only the wavelengths inside the forest window. Flux redward is T = 1.

### Source evidence [S]

- Thesis §3.4.2, pp. 144–146: z_f and Δz_f come "from the portion of the filter that is blueward of Lyα and redward of the Lyman limit". Then "the IGM model flux deficit for filter f is" Eq. 3.46.
- The passage does not say whether the deficit applies to the filter's whole flux or to the forest part only.
- **Correction:** the earlier designation of the uploaded behaviour as a bug, justified by this passage, was **too strong**. The same misattribution sits in the comment in `hydrogen_absorption.py` and in the updated expectation comment in `test_hydrogen_absorption.py`.

### Independent calculation [I, T]

`forensic/hydrogen_worked_example.md`:
- UVOT u, pivot 3467.04 Å, z = 1.85196;
- Eq. 3.46 typed from the thesis with Table 3.6 values: T_f = 0.917523;
- 51.5% of the photon weight lies blueward of Lyα.

| quantity | relative to the forest-only integral |
|---|---:|
| independent forest-only integral | 0 |
| independent whole-filter integral | −4.353% (exactly T_f × unabsorbed) |
| uploaded production | equals whole-filter (+1×10⁻⁶) |
| modified production | equals forest-only (+6×10⁻⁷) |

### Regression tests [T]

- `test_hydrogen_bandpass_regression.py`: 19/19 on the modified tree. On the uploaded tree it gives 16/19, failing the two Lyα-straddling cases and the combined case.
- It encodes the forest-only reading. So it verifies implementation against that reading, not the reading itself.
- Host DLA (Eq. 3.39) and Lyman-limit cases agree to ≤ 4×10⁻⁶. The Inoue cases share production physics.

### Actual differences

4.4% (u, z = 1.85) up to 70.7% (F775W, z = 5.29) [T]. No configured event uses `trotter2011` IGM [R].

**Status: model-definition decision (Decision 2)**, unless project specification material provides more evidence.

## 11. Per-filter vs continuous IGM

**Per-filter** [S, R]:

$$ \Delta\log F_\nu = -\frac{e^{\delta_f}}{\ln 10}\Big[e^{b_1+\tan\theta_1(z_f-z_1)}+e^{b_2+\tan\theta_2(z_f-z_2)}\Big] $$

- Eq. 3.46, with b₁ = −0.20184, θ₁ = 41.4538°, z₁ = 4.10, b₂ = 1.18711, θ₂ = 79.12°, z₂ = 6.15 (Table 3.6).
- One value per filter at z_f.
- Implemented as `trotter2011`; z_f and Δz_f are configuration inputs, not computed [R].
- `scripts/CODEX_HANDOFF.md` states that the option follows this filter-level prescription and that computing z_f from the responses is a pending task [M].

**Continuous** [R]:
- The same relation evaluated at z_abs = λ/1215.67 Å − 1 at each wavelength (Δz = 0.15, δ = 0), with total absorption blueward of the Lyman limit.
- Implemented only in `scripts/compare_trotter_lamb_reichart.py`.
- It mirrors how the thesis's Fig. 3.24 spectra are drawn [S: Fig. 3.24 caption, p. 145]. It is **my construction for comparison, not a production option**.

**Difference** [T, I]: up to **9.4%** (F775W, z = 7; `trotter_lamb_reichart/trotter_fig324_filter_integrated.csv`).

**Why it is a model choice** [Inf, supported by the algebra]:
- T is a double exponential in redshift, so T(mean z_f) ≠ mean over the window of T(z_abs).
- Both computations are integrated accurately; the difference is between two definitions of the absorption.

## 12. Dust + hydrogen interaction

Order as implemented [R]:

| | integrated rows | monochromatic rows |
|---|---|---|
| Source dust (Trotter or CCM) | per wavelength, inside the sum | applied only when 9×10¹³ ≤ ν ≤ 2.99×10¹⁵ Hz (the pre-existing `extinguishable` mask, marked "TODO: Temp use CCM range") |
| Host DLA + Lyman limit, IGM | per wavelength, inside the sum | applied to all spectral rows |
| Milky Way dust | per wavelength, inside the sum | applied last, to extinguishable rows |
| Band integration | the sum of the product of all factors (T_src·T_HI·T_MW, per wavelength) | none |

- Tested [T, I]: averaging each factor separately and then multiplying would be off by 3.3% in the combined case; the implementation matches the product-inside-the-sum reference to 5×10⁻⁵.

**Host term** (pre-existing, unchanged) [R]:
- monochromatic rows: (F·T_src·T_gas + host)·T_MW;
- integrated rows: ⟨F·T_src·T_gas·T_MW⟩ + host (host not MW-attenuated).

Which is correct depends on whether `host` is the host galaxy's observed flux or its intrinsic flux. That is not documented [R]. Host groups occur only on generic-label rows (g, r, i, z) in the current data, so there is **no effect on current fits** [R]. **Not changed.**

## 13. Dust-only / hydrogen-off behaviour

**Configuration** [R]:
- Both H I models default to `none` when not specified.
- 090424 sets them explicitly to `none`. No other event sets them.
- `trotter_source_attenuation` returns 1 outside 0.3 < x < 10.97 by design: its docstring says "intentionally unity … Lyman absorption are separate physical effects".

**Consequence** [T, I] (`forensic/leak_and_weighting.md`; 090424 posterior-median dust, A_V = 1.276): the share of the dust-attenuated band flux that originates at rest λ < 911.8 Å is:

| pair | share |
|---|---:|
| 140506A UVW2 (z = 0.889) | 58% |
| 080413B UVW1 | 29% |
| 080413B UVM2 | 28% |
| 160131A UVW1 | 14% |
| 080319B UVW1 | 11% |

For UVW2 the file's truncation at 1600 Å (§4) also limits how much of this region is represented.

**Source context** [S]: Trotter assumes total absorption blueward of the Lyman limit (p. 101: "We do not model dust extinction at frequencies above the Lyman limit (x > 10.97), since we assume total absorption …"; §3.4.1, p. 137).

**Classification:** expected behaviour of the current configuration, and an **unresolved project choice** (Decision 4). Not a code defect.

## 14. Trotter Figure 3.24

Correction of the earlier audit language [R, S, T]. Only **two** features were read from the figure, by eye, from the page image.

| # | feature | read from the figure | computed | difference |
|---|---|---:|---:|---:|
| 1 | log T just blueward of observed Lyα, z = 3 | −0.13 | −0.134 | 0.004 dex |
| 2 | same, z = 5 | −0.80 | −0.789 | 0.011 dex |

The computed values use production's `calculate_igm_transmission`, so they are not independent of production.

The other four "features" compared two **formulas** for the Lyman-limit frequency: log ν_LL = 15.52 − log(1+z) (thesis value) against log[c/(911.8 Å (1+z))], at z = 3, 5, 7 and 9. They agree to 0.003 dex. That is a constant check, **not** a figure validation.

No numerical data behind the figure were available. **Status:** visual agreement at two points only.

## 15. Lamb & Reichart comparison

**Reproduced** [T, I]: the Δν = 0.2ν frequency-space top-hat kernel from Lamb & Reichart (2000), astro-ph/0002034 (the quoted prescription). `test_lamb_reichart_tophat.py`: 5/5.

**Figure-style comparison** at z = 1, 3, 5, 10 and 20 (`fig_lamb_reichart_style.png`), with **substitutes**:
- spectrum F_ν ∝ ν⁻¹ instead of GRB 970228's SED (not available);
- Inoue (2014) IGM instead of their forest model (not available);
- dust off, per the meeting instruction [M].

Real filters are shown as points, because, as Dan noted, each filter differs [M].

Results [T]:
- At z = 1, real filters agree with the top hat to within a few percent.
- At z ≥ 10, real UVOT band averages are dominated by red-leak wings, by orders of magnitude.

**Status:** incomplete. **Not a reproduction** of the published figure.

## 16. Test results

**Environment.** Real astropy 7.2.2, dust_extinction 1.5 (CCM89), emcee 3.1.6, synphot, scienceplots, pytest and the vendored VegasAfterglow (built with upstream v2.0.1 third-party headers). Python 3.11; numba and h5py stubbed. Both trees were run identically [T]. Logs: `forensic/test_runs/`.

| category | modified tree | uploaded tree |
|---|---:|---:|
| Standalone verification checks (14 files) | 205 passed, 0 failed, **5 not executed** (Bessell files missing) | files absent |
| pytest collected | 239 | 109 |
| passed | 225 | 96 |
| failed, introduced by the change | **1** (`test_ccm_source_dust_does_not_extrapolate_past_its_uv_limit`) | 0 |
| failed, pre-existing, real | 3 (`test_values::test_from_csv`: test CSV lacks a Filter column; `test_vdh_wind` 0.953; `test_absorption_frequency_amc` 0.870) | 3 (same) |
| failed, environment | 2 (`test_plots`: LaTeX `type1ec.sty` missing) | 2 |
| collection errors, environment | 3 (`test_jetsimpy`: no jetsimpy; `test_plot_extinction`, `test_hydrogen_absorption_campaign`: synphot fetches from ssb.stsci.edu, blocked) | 3 |
| collection errors, pre-existing | 2 (`test_priors`: `PowerLawPrior` absent; `test_original_jetfit`: `jetfit.core.defns` absent) | 2 |
| skipped (declared by the test) | 3 | 3 |
| tests common to both trees | 109; **exactly 1 changed outcome** (pass → fail, above) | |
| hydrogen regression script | 19/19 | 16/19 |

**An environment-blocked test is not evidence of no regression.** "No regression" is claimed only for the 109 tests that executed on both trees.

**The changed test** [T, I]:
- Its expected value is the uploaded algorithm's plain sum, in which the CCM x = 10 step (observed 1970 Å at z = 0.97) falls inside a UVM2 bin.
- A dense independent reference with real CCM89 gives 0.589521 (converged to 6×10⁻⁸).
- The new code gives 0.589525 (+6.5×10⁻⁶). The old expectation is 0.584777 (−0.80%).
- The new value appears correct and the expectation encodes the old integrator. **The test was not changed.** A proposed change is in `FORENSIC_VALIDATION_REPORT.md` §17.

## 17. Environment limitations

What was available in the forensic sandbox, and what was not.

**Available:**
- Python 3.11, with 6 f-string lines re-quoted in trial copies (the repository needs ≥ 3.12 in `jetfit/mcmc/parameters.py` and `scripts/plot/base.py`, and ≥ 3.10 elsewhere).
- **Real** astropy, dust_extinction/CCM89, emcee and synphot, built from GitHub sources.
- **Real** vendored VegasAfterglow engine.

**Stubbed:**
- numba: `njit` pass-through; `cfunc` emulated with a ctypes callback.
- h5py: import only.

**Missing:**
- LaTeX (`type1ec.sty`);
- `jetsimpy`;
- STScI access for synphot;
- PyPI (403);
- SVO and HEASARC downloads (403), so SDSS, Bessell and UVOT White could not be obtained;
- no near-IR curves exist.

**Your machine.** Your local checkout (`PycharmProjects/VegasJetFit`) was **inspected but not modified**. It contains the earlier-round versions of `bandpass.py`, `hydrogen_absorption.py`, `mcmc.py` and `bessell_convention.py`, and no new tests. Its PyCharm interpreter is Python 3.9. The linked VM has Python 3.10 with no scipy or package access.

**Not claimed:** a full production-environment validation, or any MCMC sampling.

## 18. Changes made

**Production code (the change set under audit, relative to the upload)** [R]:

| file | change |
|---|---|
| `jetfit/core/bandpass.py` | `tabulation`; full-width ARF edge bins; ARF contiguity check; `_cell_widths`, `photon_cells`, `quantile_nodes`, `refine_photon_cells`; `DetectorType` handling; SDSS/Bessell/White slots; `response_source`; `requires_bandpass_integration` |
| `jetfit/core/bessell_convention.py` | new |
| `jetfit/core/hydrogen_absorption.py` | forest-only application of T_f (Decision 2); `hydrogen_step_wavelengths` |
| `jetfit/mcmc/mcmc.py` | refinement, cubic interpolation, transmitted-weight nodes, `sharp` routing, breakpoints, environment switches, selective mode, `bandpass_treatment` |
| `jetfit/mcmc/trotter_extinction.py` | named domain constants (values unchanged) |
| `jetfit/run.py` | `best_fit.json` provenance fields |

**Tests** [R]:
- Modified:
  - `test/core/test_bandpass.py`: 2 expectations → default within 5×10⁻⁴, legacy exact;
  - `test/core/test_hydrogen_absorption.py`: 1 expectation, forest-only;
  - `test/test_run_metadata.py`: 1 test added.
- New: 16 files in `test/core`, 3 in `test/mcmc`, and `test/reference/` (4 modules).

**Audit scripts:**
- implementation round: 6 in `scripts/`;
- forensic pass: 10 in `scripts/forensic_2026_09_25/`.

**Generated reports:** `reports/2026_09_25_filter_integration_verification/`, including `forensic/`.

**Documentation:**
- `FILTER_INTEGRATION_AUDIT_REPORT.md` (partly superseded);
- `RESPONSE_CURVE_PROVENANCE.md` (see the 220101A note in §6);
- `FORENSIC_VALIDATION_REPORT.md`;
- this note;
- `DECISION_SUMMARY_FOR_DAN.md`.

**The forensic pass and this documentation step made no production-code or test changes.**

**Known stale documentation, not edited:**
- the quick-run numbers in `mcmc.py` comments;
- the H-1 citation in the `hydrogen_absorption.py` and `test_hydrogen_absorption.py` comments;
- the 220101A sentence in `RESPONSE_CURVE_PROVENANCE.md`.

## 19. Scientific status

### Verified Complete

- Photon-counting band average implemented as in §3; legacy mode bit-identical to the upload, including at the 090424 likelihood level [T].
- Default integrator within 3.3×10⁻⁴ of an independent dense reference for smooth and declared-sharp spectra (T ≥ 10⁻⁴) [T, I].
- 52 real event/band pairs: new ≤ 0.0013%; 090424 16-node vs full-curve ≤ 6.5×10⁻⁷ [T].
- Each hydrogen implementation matches an independent calculation of its own reading [I, T].
- 8 bundled response files: checksums, units and conventions verified [T].
- 3.3 criterion formula recomputed for every pair [T].
- Provenance search completed with a negative result [R].
- Bessell Table 2 transcription and the conversion algebra [T, S].

### Implemented but Not Fully Verified

- The integrator's accuracy for model spectra other than SpectralFluxModel and VegasAfterglow on 090424 (`jetsimpy` not examined).
- The T < 10⁻⁴ regime: not certified, and not populated by current data.
- Test outcomes under Python ≥ 3.12 with real numba and h5py.
- The Bessell/SDSS/White loader paths: inert, no files.
- Selective mode: tested for wiring only; off by default.

### Blocked

- SDSS, Bessell and UVOT White curves.
- Near-IR curves.
- Instrument provenance for generic labels.
- `jetsimpy`, LaTeX, STScI and PyPI access.
- A full MCMC fit.
- The Lamb & Reichart inputs.
- Numerical data behind Trotter Fig. 3.24.

### Scientific Decisions Required

1. Weighting convention: photon-counting mean or Trotter Eq. 3.47.
2. Where the IGM factor applies: forest part only, or the whole filter.
3. Per-filter vs continuous IGM.
4. Whether hydrogen-off is intended for production fits.

Other open definitional items recorded by the audit, with no effect on current default fits:
- the definition of "crosses 3.3" (it matters only in selective mode);
- the generic-label policy (the team decision of 2026-09-13 vs Dan's request for canonical SDSS/Cousins curves [M]);
- the meaning of the host term;
- which 220101A rows are included;
- the near-IR remark.

### Remaining Technical Risk

- **No sharp-feature detection guarantee** (§9).
- **Truncated or missing response curves:** the UVW2 and UVM2 ARFs are cut at 1600 Å (and UVW2 at 8000 Å); SDSS, Bessell, White and near-IR curves are absent.
- **No full production fit** has been run under either configuration.
- **One failing regression test** (`test_ccm_source_dust`) awaiting confirmation and update.
- **`trotter2011` IGM is unusable until z_f and Δz_f are computed or curated.**
- **The environment specification is inconsistent:** `requirements.txt` pins numpy 1.23.5, which cannot build on Python 3.12, and omits astropy, scipy and emcee.

## 20. Recommended next actions

This list does not make the scientific decisions.

1. **Dan resolves the weighting convention.** If Eq. 3.47 is chosen, the photon weights and the tests change, so steps 5–9 must follow.
2. **Dan resolves where the IGM factor applies.** This only affects runs that select `trotter2011` IGM.
3. **Dan resolves per-filter vs continuous IGM.** This depends on step 2 only if per-filter is kept. If `trotter2011` is kept, z_f and Δz_f must then be computed from the responses.
4. **Dan confirms the intended hydrogen-off behaviour.** This sets each event's `igm_absorption_model` and `host_hi_absorption_model`.
5. **Run the complete Python ≥ 3.12 environment** (real numba and h5py): `RUN_TESTS.sh` and `pytest test/`. Expect only the failures listed in §16.
6. **Run the 090424 fit twice**, default vs legacy (`scripts/run_090424_extinction_long_variant.sh`, the second time with the four legacy variables), and compare posteriors. This follows steps 1–5, since those can change the default.
7. **Update the CCM regression test** if the dense-reference result is confirmed in step 5.
8. **Resolve missing response curves and provenance** (`RESPONSE_CURVE_PROVENANCE.md`), including the 220101A row choice. This is independent of steps 1–4.
9. **Re-run the final test suite** after steps 1–8.
