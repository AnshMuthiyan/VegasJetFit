# GRB 220101A: HST rows (correction prepared 2026-12-24, original file unchanged)

`220101A.csv` contains each of the two HST measurements twice:

| Time [d] | Value [mJy] | ±1σ | HST row (Include) | Generic duplicate (Include) |
|---|---|---|---|---|
| 36.97 | 8.24e-05 | 5.85e-06 | `F775W`, CalGroup `F775W_offset` (0) | `i`, `i_offset` (1) |
| 37.04 | 2.208e-04 | 9.94e-06 | `F125W`, CalGroup `F125W_offset` (0) | `J`, `J_offset` (1) |

The duplicates match in time, value and both uncertainties. Fits therefore used the HST photometry under
the generic labels, which the canonical policy maps to SDSS i and 2MASS J. HST/WFC3 F775W and F125W
have verified instrument responses.

`220101A_hst_corrected_20261224.csv` changes exactly these four rows:
- The two HST rows: `Include` 0 → 1, and `CalGroup` set to `i_offset` / `J_offset`. That is the
  calibration group the same measurements had in the fits, so `parameters.toml` needs no change.
- The two generic duplicates: `Include` 1 → 0.

No other `i` or `J` row is touched: 23 ground-based `i`/`J` rows stay generic.

Alternative, not implemented because it is a calibration-model choice: give the HST rows their own
offsets by un-commenting `F775W_offset` (σ = 0.03) and `F125W_offset` (σ = 0.04) in `parameters.toml`
and keeping their original CalGroups.

Use: `--obs jetfit/resources/grbs/220101A/220101A_hst_corrected_20261224.csv`.
