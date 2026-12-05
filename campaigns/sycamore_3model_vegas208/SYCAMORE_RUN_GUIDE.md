<!-- Guide for running all 30 VegasAfterglow 2.0.8 GRB fits (10 bursts x 3 models, 25 cores each) on UNC Sycamore using SLURM. -->

# Running the 3-Model GRB Campaign on UNC Sycamore (SLURM)

This directory (`campaigns/sycamore_3model_vegas208/`) packages all **30** runs (**10 bursts × 3 models**) configured for **25 cores per run** using `VegasAfterglow==2.0.8`:

1. **`powerlaw`** — Historical power-law CSM model (`PowerlawJetVegasDylanSpectrumModel`, `n017`, `k`, CCM89 dust).
2. **`wall`** — New spherical wall model (`StructuredSpheroidShellVegasDylanSpectrumModel`, `R_bubble`, `n_bubble` prior `[-6, 10]`, `omega`, `q = 1`, CCM89 dust).
3. **`wall_trotter_dust`** — Spherical wall model with **Trotter (2011)** source-frame dust extinction turned on (`source_extinction_model = 'trotter2011'`, fitting `av_source_frame`, `c2`, `c4`, and the 8 correlated `delta_*` nuisance parameters).

Each job runs `parallel_tempered` MCMC (`ntemps = 5`, `num_walkers = 100`, `burn_length = 1000`, `run_length = 5000`, `checkpoint_interval = 100`) on **`25` cores**, giving **100% wave efficiency** (`250 / 25 = 10` balanced evaluation waves per half-step with zero idle cores).

---

## Step 1: Connect and Copy the Project to Sycamore

1. If you are off-campus, connect to the **UNC VPN** first.
2. SSH to Sycamore:
   ```bash
   ssh <your_onyen>@sycamore.unc.edu
   ```
3. Put the repository in your **group project / work storage** (UNC notes `/hickory/users` is not backed up, and compute nodes cannot rely on desktop paths). For example, from your local machine or via `git clone`/`rsync`:
   ```bash
   rsync -av --exclude 'amrvac_simulations' --exclude '.venv' --exclude '__pycache__' \
     "WallVegasAMpy/VegasJetFit/" "<your_onyen>@sycamore.unc.edu:/proj/<your_group>/$USER/VegasJetFit/"
   ```
   Then on Sycamore:
   ```bash
   cd /proj/<your_group>/$USER/VegasJetFit
   mkdir -p logs
   ```

> [!NOTE]
> Make sure you run heavy setup/testing inside your project directory, **never** run MCMC fits on a Sycamore login node.

---

## Step 2: Create the `VegasAfterglow==2.0.8` Python Environment

On the login node (which has internet access for `pip` and Astropy filter caching), run:

```bash
bash campaigns/sycamore_3model_vegas208/setup_sycamore_env.sh
```

What this script does:
- Finds Python `>= 3.11` (or attempts `module load python/3.12` — if your shell does not have Python >= 3.11 yet, run `module avail python`, load one, and re-run).
- Creates `.venv_sycamore_vegas208` inside the repo root.
- Installs `VegasAfterglow==2.0.8`, `numpy`, `scipy`, `pandas`, `matplotlib`, `astropy`, `dust-extinction`, `synphot`, `emcee`, `ptemcee`, `corner`, `typing-extensions`.
- Pre-warms `astropy`/`synphot` filter files so offline compute nodes do not stall trying to fetch passbands.

*(If you want the venv stored elsewhere, set `VENV_DIR=/path/to/venv` when running both `setup_sycamore_env.sh` and `sbatch --export=ALL,VENV_DIR=/path/to/venv ...`.)*

---

## Step 3: Run the 3-Task Pilot Check First

Before queuing all 30 multi-day jobs, submit the 1-hour, 25-core pilot on `050525A` across all 3 models (`array=0-2`):

```bash
sbatch campaigns/sycamore_3model_vegas208/submit_sycamore_pilot.sbatch
```

*(If your lab allocation requires a SLURM account flag on Sycamore, add `--account=<pi_account>` to `sbatch` or edit the `#SBATCH` header.)*

Watch the pilot queue and check logs once complete:
```bash
squeue -u $USER
cat logs/grb_pilot208_*.out
```

Confirm every task prints `PREFLIGHT_OK` with finite `scores=[...]`. That verifies `VegasAfterglow==2.0.8`, 25-core worker access on the `small` partition, and finite likelihood evaluation for `powerlaw`, `wall`, and `wall_trotter_dust`.

---

## Step 4: Submit Production Jobs (Phase 1: Powerlaw + Wall First, Dust Later)

Sycamore's `small` partition allows `2–192` cores per job and up to `5 days` (`5-00:00:00`) walltime. Notice that `batch` requires `>= 48` cores, so **25-core jobs must stay on `--partition=small`**.

### Phase 1 — Run the 20 priority `powerlaw` + `wall` fits first
```bash
sbatch campaigns/sycamore_3model_vegas208/submit_sycamore_powerlaw_wall.sbatch
```
*(Or throttle concurrency, e.g. at most 6 × 25 = 150 cores at a time: `sbatch --array=0,1,3,4,6,7,9,10,12,13,15,16,18,19,21,22,24,25,27,28%6 campaigns/sycamore_3model_vegas208/submit_sycamore_powerlaw_wall.sbatch`.)*

### Phase 2 — Run the 10 `wall_trotter_dust` fits when ready
Later, submit the dust runs separately:
```bash
sbatch campaigns/sycamore_3model_vegas208/submit_sycamore_dust.sbatch
```
Or queue Phase 2 automatically so SLURM only starts it after Phase 1 finishes:
```bash
sbatch --dependency=afterany:<PHASE1_JOBID> campaigns/sycamore_3model_vegas208/submit_sycamore_dust.sbatch
```

*(If you ever want all 30 submitted together at once, `submit_sycamore_array.sbatch` is still available.)*

---

## Step 5: Monitor Progress & Resume After the 5-Day Time Limit

Check running/pending jobs:
```bash
squeue -u $USER
```

Check completed/timed-out array tasks and peak memory usage (`MaxRSS`):
```bash
sacct -j <JOBID> --format=JobID%18,JobName,State,Elapsed,MaxRSS,ExitCode
```

Check which runs have `completed.json` vs `pt_resume_state.npz`:
```bash
for d in results/sycamore_3model_vegas208/*/*; do
  if [[ -f "$d/completed.json" ]]; then
    echo "DONE: $d"
  elif [[ -f "$d/pt_resume_state.npz" ]]; then
    echo "CHECKPOINTED: $d"
  else
    echo "PENDING/RUNNING: $d"
  fi
done
```

### Auto-Resume Support
Checkpoints are written every **100 iterations** (`pt_resume_state.npz`). Because `submit_sycamore_array.sbatch` passes `--resume`, if a long burst hits the 5-day SLURM time limit (`TIMEOUT`), simply resubmit the unfinished array IDs:
```bash
sbatch --array=<comma_separated_ids> campaigns/sycamore_3model_vegas208/submit_sycamore_array.sbatch
```
Already completed jobs print `ALREADY_COMPLETE` and exit immediately; checkpointed jobs resume seamlessly from `pt_resume_state.npz`.

---

## Step 6: Outputs and Post-Fit Plots

When each job finishes, `run_sycamore_case.py` writes outputs to `results/sycamore_3model_vegas208/<EVENT>/<VARIANT>/`:

- `chain.npz`, `pt_resume_state.npz`, `best_fit.json`, `completed.json`, `preflight.json`
- `plots/light_curve.pdf`, `plots/residuals.pdf`, `plots/radius_vs_observer_time.pdf`
- `plots/walker_density_profiles.pdf/.png` — density profile `n(r)` across all 100 terminal cold walkers plus highest-posterior profile over the light-curve radius track (`cm` and `pc`)
- `plots/walker_effective_k.csv`, `plots/walker_effective_k.pdf/.png`, and `effective_k_over_light_curve` inside `plots/fit_diagnostics.json`
- `plots/posterior_parameters.csv` (including `q16`, `median`, `q84`, `mean`, `std`, `selected_sample`)
- `plots/corner_medium.pdf/.png`, `plots/corner_core.pdf/.png`, and (for `wall_trotter_dust`) `plots/corner_dust.pdf/.png` — all annotated with `best ± std`

If you want to regenerate plots across all finished runs in batch:
```bash
sbatch campaigns/sycamore_3model_vegas208/submit_sycamore_plots.sbatch
```

---

## Array Task Table (`tasks.tsv`)

| `array_id` | Event | Variant | Model | Dust | Dim |
|---:|---|---|---|---:|---:|
| 0 | `050525A` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 23 |
| 1 | `050525A` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 24 |
| 2 | `050525A` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 34 |
| 3 | `050922C` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 15 |
| 4 | `050922C` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 16 |
| 5 | `050922C` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 26 |
| 6 | `080319B` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 37 |
| 7 | `080319B` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 38 |
| 8 | `080319B` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 48 |
| 9 | `080413B` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 28 |
| 10 | `080413B` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 29 |
| 11 | `080413B` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 39 |
| 12 | `090618` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 16 |
| 13 | `090618` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 17 |
| 14 | `090618` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 27 |
| 15 | `111228A` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 34 |
| 16 | `111228A` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 35 |
| 17 | `111228A` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 45 |
| 18 | `130612A` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 15 |
| 19 | `130612A` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 16 |
| 20 | `130612A` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 26 |
| 21 | `131030A` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 19 |
| 22 | `131030A` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 20 |
| 23 | `131030A` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 30 |
| 24 | `140506A` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 26 |
| 25 | `140506A` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 27 |
| 26 | `140506A` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 37 |
| 27 | `221009A` | `powerlaw` | `PowerlawJetVegasDylanSpectrumModel` | `ccm89` | 22 |
| 28 | `221009A` | `wall` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `ccm89` | 23 |
| 29 | `221009A` | `wall_trotter_dust` | `StructuredSpheroidShellVegasDylanSpectrumModel` | `trotter2011` | 33 |
