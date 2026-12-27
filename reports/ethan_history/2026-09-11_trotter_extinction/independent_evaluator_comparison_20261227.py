"""Re-measure agreement between the final Trotter source-dust path and Jonathan Keohane's
independent thesis evaluator (commit e08431a9, jetfit/mcmc/trotter_extinction.py before the
2026-09-13 integration). Run from the repository root:

    python reports/ethan_history/2026-09-11_trotter_extinction/independent_evaluator_comparison_20261227.py

Result on 2026-12-27 (60 random parameter sets, 200,007 points each over 0.3 < x < 10.97):
max |A_ref/A_final - 1| = 5.6e-15 (|A| > 1e-3 mag); max |T_ref/T_final - 1| = 2.6e-14.
"""
import importlib.util, subprocess, sys, tempfile, pathlib
import numpy as np

root = pathlib.Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
sys.path.insert(0, str(root))
src = subprocess.check_output(["git", "-C", str(root), "show", "e08431a9:jetfit/mcmc/trotter_extinction.py"], text=True)
tmp = pathlib.Path(tempfile.mkdtemp()) / "jk_trotter_extinction_e08431a9.py"
tmp.write_text(src)
spec = importlib.util.spec_from_file_location("jk", tmp); jk = importlib.util.module_from_spec(spec); spec.loader.exec_module(jk)
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation as final

x = np.concatenate([np.linspace(0.3001, 10.9699, 200001), [1.82, 3.3, 1.1, 5.9, 1.82 - 1e-12, 3.3 + 1e-12]])
rng = np.random.default_rng(1)
worst_T = worst_A = 0.0
for _ in range(60):
    ext = dict(av_source_frame=rng.uniform(0.05, 3), c2=rng.uniform(-0.2, 1.5), c4=rng.uniform(0, 1))
    for k in jk.TrotterDustPrior.delta_sigmas:
        ext[k] = rng.normal(0, 0.05)
    t_ref, t_fin = jk.trotter_source_attenuation(x, ext), final(x, ext)
    worst_T = max(worst_T, np.max(np.abs(t_ref / t_fin - 1)))
    a_ref, a_fin = -2.5 * np.log10(t_ref), -2.5 * np.log10(t_fin)
    m = np.abs(a_fin) > 1e-3
    worst_A = max(worst_A, np.max(np.abs(a_ref[m] / a_fin[m] - 1)))
print(f"points/case {x.size}; max rel diff A_lambda = {worst_A:.2e}; T = {worst_T:.2e}")
