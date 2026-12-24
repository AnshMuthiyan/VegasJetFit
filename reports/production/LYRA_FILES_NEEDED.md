# Files needed from Lyra (historical saved fits)

Needed only for the **historical comparison**: repeating the November 2026 fixed-parameter exposure survey
on the repaired engine. The release itself does not depend on them.

**Easiest:** on Lyra, from the JetFit checkout that holds `jetfit/results/`, run

```bash
python3 scripts/production/package_lyra_fits.py              # 7 priority fits, no chains (small)
python3 scripts/production/package_lyra_fits.py --all --with-chains   # full 15-fit survey inputs
```

The script copies the files below and checks each one against the SHA-256 recorded on 17 Nov 2026
(archive `source_hashes.csv`). It prints `ok`, `MISSING` or `CHECKSUM DIFFERS` per file and writes
`lyra_saved_fits_<date>.zip`. Send me that zip. It also includes `scripts/build_powerlaw_radius_ranges.py`
if present; the archive's audit scripts import it.

Per fit, under `jetfit/results/<fit tag>/`: `model.toml`, `obs.csv`, `best_fit.json` (required);
`chain.npz` (only for posterior-sample checks).

| Priority | Event | Nov ΔlnL (anchor − original) | Fit tag |
|---|---|---:|---|
| yes | 111228A | -141.765 | `111228A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_veryfine_5temp_500x3000_v1` |
| yes | 090424 | -107.179 | `090424_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_alluv_v2` |
| yes | 160131A | -48.815 | `160131A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1` |
| yes | 050922C | -16.509 | `050922C_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1` |
| yes | 210905A | -12.356 | `210905A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_veryfine_5temp_500x3000_v1` |
| yes | 221009A | +5.388 | `221009A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_fine_5temp_500x3000_v1` |
| yes | 220101A | -4.131 | `220101A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2` |
|  | 050525A |  | `050525A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1` |
|  | 080319B |  | `080319B_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1` |
|  | 080413B |  | `080413B_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2` |
|  | 090618 |  | `090618_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2` |
|  | 130612A |  | `130612A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_fine_5temp_500x3000_v1` |
|  | 131030A |  | `131030A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1` |
|  | 140506A |  | `140506A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2` |
|  | 171010A |  | `171010A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1` |

Also useful if available: the 100 saved cold-temperature 090424 Trotter seed positions used for the
−113.1 median (already in this repository as `run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz`;
no action needed). Those are seed positions from an older fit, not posterior samples.
