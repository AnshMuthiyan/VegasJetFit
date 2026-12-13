<!-- Guide for running all 10 free-q spheroidal wall fits (100 cores each) on UNC Sycamore lowpri via SLURM. -->

# Running Free-q Spheroidal Wall Fits on UNC Sycamore (`lowpri`, 100 Cores/Job)

This directory (`campaigns/sycamore_free_q_vegas208/`) packages the **10** `wall_free_q` runs (`StructuredSpheroidShellVegasDylanSpectrumModel` with **`q` thawed linearly in `[0.1, 10.0]`**, `n_bubble` log10 `[-6, 10]`, CCM89 dust, `VegasAfterglow==2.0.8`):

- Seeded from your converged Phase 1 2.0.8 `wall` 5-temperature terminal clouds (`pt_resume_state.npz`), with `q` initialized around `1.0` on the cold chain and spanning `[0.15, 9.5]` on hot temperatures.
- Configured for **`100` cores per job** on Sycamore's **`lowpri`** partition (240 GB RAM, `--requeue` enabled, `checkpoint_interval = 50`). Because each PT half-step evaluates `5 × 50 = 250` walkers, 100 cores runs 3 fast waves (`100 + 100 + 50`) per half-step with roughly ~2.5–3.3× speedup over 25 cores.

---

## Step 1: Pull the Updated Branch on Sycamore

```bash
cd /nas/sycamore/home/muthiyan/VegasJetFit/VegasJetFit
git pull
mkdir -p logs
```
*(Your existing `.venv_sycamore_vegas208` is already set up — no need to recreate it.)*

---

## Step 2: Run the 1-Task Pilot First (`050525A/wall_free_q`, 100 Cores)

```bash
sbatch campaigns/sycamore_free_q_vegas208/submit_lowpri_pilot.sbatch
```

Watch the queue (`squeue -u $USER`) and confirm `PREFLIGHT_OK` once it finishes:
```bash
cat logs/grb_fq_pilot_*.out
```

---

## Step 3: Submit All 10 Free-q Jobs on `lowpri`

```bash
sbatch campaigns/sycamore_free_q_vegas208/submit_lowpri_free_q.sbatch
```

*(If `lowpri` preempts a task, `#SBATCH --requeue` + `--resume` automatically re-queues it from the last 50-step checkpoint. To limit concurrency, pass `--array=0-9%N`.)*

---

## Step 4: Monitor & Pull Results

Check SLURM queue & states:
```bash
squeue -u $USER -r
sacct -j <JOBID> --format=JobID%18,State%14,Elapsed,MaxRSS,ExitCode
```

Check live burn/production progress across all 10 `wall_free_q` runs:
```bash
.venv_sycamore_vegas208/bin/python -c "
import datetime, json, pathlib, numpy as np
for d in sorted(pathlib.Path('results/sycamore_3model_vegas208').glob('*/wall_free_q')):
    ev = d.parent.name
    if (d / 'completed.json').exists():
        c = json.loads((d / 'completed.json').read_text())
        print(f'{ev:8s} DONE  nmap={c.get(\"nmap\", float(\"nan\")):.2f}')
        continue
    p = d / 'pt_resume_state.npz'
    if not p.exists():
        continue
    try:
        z = np.load(p, allow_pickle=False)
        ph = str(np.asarray(z['phase']).item()) if 'phase' in z else 'production'
        mt = datetime.datetime.fromtimestamp(p.stat().st_mtime).strftime('%H:%M:%S')
        if ph == 'burn':
            print(f'{ev:8s} BURN {int(z[\"burn_completed_iterations\"]):4d}/1000 (saved {mt})')
        else:
            print(f'{ev:8s} PROD {int(z[\"completed_iterations\"]):4d}/5000 (saved {mt})')
    except Exception as e:
        print(f'{ev:8s} BUSY ({type(e).__name__})')
"
```

Outputs land in `results/sycamore_3model_vegas208/<EVENT>/wall_free_q/`, including `plots/corner_medium.png` (`R_bubble`, `q`, `n_bubble`, `omega` with `best ± std`), `plots/anisotropy_density_profiles.png`, `plots/walker_density_profiles.png`, `plots/walker_effective_k.png`, and `plots/fit_diagnostics.json`.

---

## Array Task Table (`tasks.tsv`)

| `array_id` | Event | Variant | Dim |
|---:|---|---|---:|
| 0 | `050525A` | `wall_free_q` | 25 |
| 1 | `050922C` | `wall_free_q` | 17 |
| 2 | `080319B` | `wall_free_q` | 39 |
| 3 | `080413B` | `wall_free_q` | 30 |
| 4 | `090618` | `wall_free_q` | 18 |
| 5 | `111228A` | `wall_free_q` | 36 |
| 6 | `130612A` | `wall_free_q` | 17 |
| 7 | `131030A` | `wall_free_q` | 21 |
| 8 | `140506A` | `wall_free_q` | 28 |
| 9 | `221009A` | `wall_free_q` | 24 |
