# cluster: Slurm jobs on Sycamore for VegasJetFit

Adapted from `optical-radio-transient/cluster` for `WallVegasAMpy/VegasJetFit` (stdlib-only Python >= 3.11, zero imports from `jetfit`).

A campaign declares its jobs in a `jobs.toml`; `cluster` checks partition limits, submits through Slurm, records the exact commit & dirty status of what ran, reads live MCMC checkpoint progress (`BURN` / `PROD` / `DONE`), and fetches completed outputs back to your Windows laptop in one SSH connection.

Cluster facts live in [site.toml](site.toml):
- Default clone on Sycamore: `/nas/sycamore/home/{onyen}/VegasJetFit/VegasJetFit` (override with `SYCAMORE_CLONE`).
- Default host: `sycamore.unc.edu` (set `SYCAMORE_HOST=muthiyan@sycamore.unc.edu` or add a `Host sycamore` entry in `~/.ssh/config`).

## One-Time Laptop Setup (Windows PowerShell)

Add this to `C:\Users\<you>\.ssh\config` (or set `$env:SYCAMORE_HOST = "muthiyan@sycamore.unc.edu"`):

```sshconfig
Host sycamore
    HostName sycamore.unc.edu
    User muthiyan
```

Then set (for the current shell, or permanently via System Environment Variables):

```powershell
$env:SYCAMORE_HOST = "sycamore"
```

## Commands

- **On Sycamore (bash):** `cluster/bin/cluster -C campaigns/<campaign> <command>`
- **On Windows (PowerShell):** `.\WallVegasAMpy\VegasJetFit\cluster\bin\cluster.cmd -C WallVegasAMpy\VegasJetFit\campaigns\<campaign> <command>`

| Command | Where | What it does |
| --- | --- | --- |
| `jobs` | anywhere | Lists the campaign's jobs, CPUs, memory, wall time, and array spec. |
| `setup` | login node | Creates or updates the project's venv (`venv` in `jobs.toml` or `work/venv`) and runs `check`. |
| `run JOB` | login node | Runs one job in the foreground (`srun`) and returns its exit code. Not recorded. |
| `submit JOB...` | login node | Checks partition limits, refuses duplicate active jobs, submits in order (with `after` deps), records commit & IDs in `work/jobs.json`. |
| `status [-f [S]]` | login node | Shows Slurm queue/ended state, per-task MCMC checkpoint progress (`BURN`/`PROD`/`NO_PLOTS`/`DONE`, even for legacy `.sbatch` runs), and end of newest log. `-f` polls every `S` s (default 60, min 30). |
| `log JOB` | login node | Prints the latest log of a job. |
| `cancel JOB` | login node | Runs `scancel` on queued/running submissions of `JOB`. |
| `fetch JOB [--task X] [--light] [--force] [--allow-missing-plots]` | laptop | Pulls finished output folders over **one SSH connection** (verifies complete `plots/` by default so you get plots on the first pull, creates missing parent directories, and backs up replaced local folders to `work/replaced/`). |

`run` and `submit` also accept `--cpus`, `--mem`, `--time`, `--partition`, `--array`, and `--dry-run`.

**Environment overrides:** `SYCAMORE_HOST`, `SYCAMORE_PARTITION`, `SYCAMORE_ACCOUNT`, `SYCAMORE_PYTHON_MODULE`, `SYCAMORE_CLONE` (legacy `SORT_*` names also accepted if `SYCAMORE_*` is unset).

## Common Workflows

### Check live Wave v2 / Wave v2b status on Sycamore
```bash
cd /nas/sycamore/home/muthiyan/VegasJetFit/VegasJetFit
cluster/bin/cluster -C campaigns/sycamore_wave_v2_nospread_vegas208 status
cluster/bin/cluster -C campaigns/sycamore_wave_v2b_nospread_vegas208 status
```

### Pull completed runs to Windows (single SSH connection)
```powershell
$env:SYCAMORE_HOST = "muthiyan@sycamore.unc.edu"

# Pull all completed tasks from Wave v2 non-spread (e.g. 160131A/wall and 140506A/wall):
.\WallVegasAMpy\VegasJetFit\cluster\bin\cluster.cmd -C WallVegasAMpy\VegasJetFit\campaigns\sycamore_wave_v2_nospread_vegas208 fetch small_25c

# Pull a single task by array ID or EVENT/VARIANT:
.\WallVegasAMpy\VegasJetFit\cluster\bin\cluster.cmd -C WallVegasAMpy\VegasJetFit\campaigns\sycamore_wave_v2_nospread_vegas208 fetch small_25c --task 160131A/wall

# Skip huge chain.npz / pt_resume_state.npz (JSONs, CSVs, plots only):
.\WallVegasAMpy\VegasJetFit\cluster\bin\cluster.cmd -C WallVegasAMpy\VegasJetFit\campaigns\sycamore_wave_v2_nospread_vegas208 fetch small_25c --light
```

> `fetch` automatically works for **both** jobs submitted via `cluster submit` (using `work/done/JOB.<task>.files`) **and** legacy `.sbatch` runs (falling back to `<out_dir>/completed.json`). By default it checks that `plots/fit_diagnostics.json`, `plots/light_curve.pdf`, and `plots/corner_core.pdf` are all present before fetching or replacing local files (runs with `completed.json` but missing/incomplete `plots/` show as `NO_PLOTS` in `status` and are skipped unless you pass `--allow-missing-plots`).

### Dry-run / submit a future campaign
```bash
cluster/bin/cluster -C campaigns/sycamore_wave_v2b_nospread_vegas208 submit batch_50c small_25c --dry-run
cluster/bin/cluster -C campaigns/sycamore_wave_v2b_nospread_vegas208 submit batch_50c small_25c
```

## Creating a New Campaign `jobs.toml`

```toml
[project]
name = "mycamp"
cwd = "../.."
venv = "../../.venv_sycamore_vegas208"
requirements = "../sycamore_3model_vegas208/requirements_sycamore_vegas208.txt"
check = "import VegasAfterglow; assert VegasAfterglow.__version__ == '2.0.8'"
code = ["jetfit", "campaigns/sycamore_3model_vegas208", "campaigns/my_campaign"]

[job.small_25c]
cpus = 25
mem = "80G"
time = "5-00:00:00"
partition = "small"
array = "0-4%5"
tasks_tsv = "tasks_small_25c.tsv"
run = "python -u campaigns/sycamore_3model_vegas208/run_task_from_tsv.py campaigns/my_campaign/tasks_small_25c.tsv --workers {cpus}"
about = "Short description"
```

Everything `cluster` writes lives under `campaigns/<campaign>/work/` (gitignored via `campaigns/*/work/`).

## Tests

- On Windows (stdlib `unittest`):
  ```powershell
  .venv\Scripts\python.exe -m unittest WallVegasAMpy/VegasJetFit/cluster/tests/test_windows_compat.py -v
  ```
- On Sycamore (full fake-Slurm `pytest` suite):
  ```bash
  cd cluster && pytest tests -q
  ```
