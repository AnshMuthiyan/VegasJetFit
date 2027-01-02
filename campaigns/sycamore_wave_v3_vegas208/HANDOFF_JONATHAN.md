# Wave v3 GRB Afterglow Runs — Handoff Guide (Jonathan's Machines)

This package contains **18 unstarted Wave v3 MCMC runs** (`VegasAfterglow 2.0.8`) ready to run on Linux/macOS/Windows workstations or servers with **no Slurm required**.

*(The other 8 Wave v3 runs are already accounted for: tasks `0–5` are running on Sycamore, and `160131A/wall` + `160131A/powerlaw` are running on our local modeling servers via `tasks_local_2.tsv`.)*

---

## 1. Clone / Pull the Repo

```bash
git clone -b codex/vegas208-wall-reproduction-20261201 https://github.com/AnshMuthiyan/VegasJetFit.git
cd VegasJetFit
```

If you already have a clone:
```bash
git fetch origin codex/vegas208-wall-reproduction-20261201
git checkout codex/vegas208-wall-reproduction-20261201
git pull origin codex/vegas208-wall-reproduction-20261201
```

---

## 2. Python Environment Setup

Requires **Python 3.12+** and **`VegasAfterglow==2.0.8`** (exact version is checked at runtime):

```bash
python3 -m venv .venv_wave_v3
source .venv_wave_v3/bin/activate
pip install --upgrade pip
pip install -r campaigns/sycamore_3model_vegas208/requirements_sycamore_vegas208.txt
```

Quick 1-line check:
```bash
python -c "import VegasAfterglow, jetfit; assert VegasAfterglow.__version__ == '2.0.8'; print('OK:', VegasAfterglow.__version__)"
```

---

## 3. Your 18 Assigned Runs (`tasks_jonathan.tsv`)

All 18 cases are self-contained under `campaigns/sycamore_wave_v3_vegas208/cases/<EVENT>/<VARIANT>/` and include:
* **Trotter 2011** dust extinction + **Trotter 2011** IGM + **Trotter 2011** host H I (`nhi_host`)
* **Fast Bandpass integration** (`verified`, `canonical` filter policy, `selective` $x_{\text{rest}} \ge 3.3\,\mu\text{m}^{-1}$, `16` nodes, `0.20 dex` shared IR-to-UV grid)
* **1-call `4-GL` X-ray quadrature**, deduplicated `obs.csv`, `lateral_spreading = False`
* **`vegas_rtol = 1e-8`** on `130612A/wall` (`omega ∈ [0.01, 1.0]`); `vegas_rtol = 1e-6` + automatic `> 50%` end-of-burn `NaN`-cell gate (`1e-6 → 1e-8`) on all other runs
* **MCMC settings:** Parallel-tempered `emcee` (`5` temps × `100` walkers, `1,000` burn + `5,000` prod, checkpoints every `100` steps)
* **Automatic post-fit plotting:** light curve, residuals, density profiles, effective $k$, spectral breaks, and **4 corner plots** (`corner_core` with `slop`, `corner_medium`, `corner_offsets`, `corner_all`)

| ID | Event | Variant | Dim | $N_{\text{obs}}$ | `rtol` | Speed Tier |
|---:|---|---|---:|---:|---|---|
| 0 | `130612A` | `wall` | 27 | 51 | `1e-8` | Fast–Medium |
| 1 | `131030A` | `wall` | 30 | 379 | `1e-6` | Medium |
| 2 | `140506A` | `wall` | 38 | 207 | `1e-6` | Medium |
| 3 | `221009A` | `wall` | 33 | 1249 | `1e-6` | Medium–Heavy |
| 4 | `050525A` | `powerlaw` | 34 | 110 | `1e-6` | Fast |
| 5 | `050922C` | `powerlaw` | 26 | 255 | `1e-6` | Fast |
| 6 | `080319B` | `powerlaw` | 47 | 2259 | `1e-6` | Medium–Heavy |
| 7 | `080413B` | `powerlaw` | 38 | 481 | `1e-6` | Medium |
| 8 | `090618` | `powerlaw` | 27 | 1026 | `1e-6` | Fast |
| 9 | `111228A` | `powerlaw` | 45 | 572 | `1e-6` | Medium |
| 10 | `130612A` | `powerlaw` | 25 | 51 | `1e-6` | Fast |
| 11 | `131030A` | `powerlaw` | 30 | 379 | `1e-6` | Fast |
| 12 | `140506A` | `powerlaw` | 37 | 207 | `1e-6` | Fast |
| 13 | `221009A` | `powerlaw` | 33 | 1249 | `1e-6` | Fast–Medium |
| 14 | `080319B` | `wall_rs` | 56 | 2549 | `1e-6` | Heavy (RS) |
| 15 | `080319B` | `powerlaw_rs` | 55 | 2549 | `1e-6` | Heavy (RS) |
| 16 | `221009A` | `wall_rs` | 37 | 1249 | `1e-6` | Heavy (RS) |
| 17 | `221009A` | `powerlaw_rs` | 36 | 1249 | `1e-6` | Medium–Heavy (RS) |

---

## 4. How to Run

### A. Quick 1-walker pilot check first (~1–2 min)
Verifies every case loads and evaluates finite log-posterior on your machine:
```bash
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 4 --pilot
```

### B. Run on one or more machines
Set `--workers` to the number of CPU cores you want to give each run (good choices: `16`, `25`, `32`, or `50`; since `num_walkers = 100`, divisors/near-divisors of `100` like `20`, `25`, `50` scale best).

**Option 1 — Run all 18 sequentially on one machine:**
```bash
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25
```

**Option 2 — Split across multiple machines cleanly using `--start` / `--end`:**
```bash
# Machine 1 (walls + fast powerlaws, IDs 0-5):
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --start 0 --end 5

# Machine 2 (powerlaws, IDs 6-13):
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --start 6 --end 13

# Machine 3 (the 4 reverse-shock runs, IDs 14-17):
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --start 14 --end 17
```

**Option 3 — Run specific bursts by name:**
```bash
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --only 130612A/wall 221009A/wall
```

> **Safe to stop & resume anytime:** Checkpoints are saved every 100 iterations to `results/sycamore_wave_v3_vegas208/<EVENT>/<VARIANT>/pt_resume_state.npz`. Simply re-run the exact same command and it automatically resumes from the last checkpoint and skips any already-completed runs (`completed.json`).
>
> **Tip:** Run inside `tmux` or `screen` (and redirect stdout/stderr to a log file, e.g. `... 2>&1 | tee wave_v3.log`) so SSH disconnects don't interrupt runs.

---

## 5. Checking Progress

```bash
python -c '
import glob, json, os, time, numpy as np
for d in sorted(glob.glob("results/sycamore_wave_v3_vegas208/*/*")):
    label = "/".join(d.replace("\\", "/").split("/")[-2:])
    bf = os.path.join(d, "best_fit.json")
    ck = os.path.join(d, "pt_resume_state.npz")
    if os.path.exists(bf):
        nm = json.load(open(bf)).get("nmap", float("nan"))
        ts = time.strftime("%m-%d %H:%M", time.localtime(os.path.getmtime(bf)))
        print(f"  {label:24s} DONE (nmap={nm:.1f})  ({ts})")
    elif os.path.exists(ck):
        z = np.load(ck, allow_pickle=True)
        ts = time.strftime("%m-%d %H:%M", time.localtime(os.path.getmtime(ck)))
        print(f"  {label:24s} {str(z[\"phase\"]).upper():5s} {int(z[\"completed_iterations\"]):4d}/{int(z[\"target_iterations\"])}  ({ts})")
'
```

---

## 6. What to Send Back

Each completed run writes to:
```text
results/sycamore_wave_v3_vegas208/<EVENT>/<VARIANT>/
├── best_fit.json
├── completed.json
├── preflight.json
├── run_provenance.json
├── chain.npz                 (~100-180 MB)
└── plots/                    (light_curve.pdf, residuals.pdf, walker_density_profiles,
                               walker_effective_k, frequencies, corner_core/medium/offsets/all,
                               fit_diagnostics.json, posterior_parameters.csv)
```

You can delete `pt_resume_state.npz` after `completed.json` and `plots/` are present (it's only needed for resuming an interrupted run), and zip/tar or transfer `results/sycamore_wave_v3_vegas208/` back to Ansh.
