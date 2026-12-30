#!/usr/bin/env python3
"""Show that GRB 250129A's migrated config computes the same afterglow as the original.

Extracts the FireballModel of commit f5b1b94b (the code parameters.toml was written
for) into a temporary directory, evaluates both models at the same physical inputs
(old names E, rho0, X, dL; new names E52, n017, hmf, dL28) and compares the spectral
characteristics. Run from the repository root:  python scripts/production/check_250129A_migration.py
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SNIPPET = r'''
import json, sys, numpy as np
from jetfit.models.fireball import FireballModel
t = np.geomspace(0.01, 30, 9)
v = dict(E=10**0.7, p=2.25, eps_b=10**-2.5, eps_e=10**-1.2, z=2.151, dL=5.4, rho0=10**0.3, k=1.2, X=0.7)
if sys.argv[1] == "old":
    m = FireballModel(**v)
else:
    m = FireballModel(E52=v["E"], p=v["p"], eps_b=v["eps_b"], eps_e=v["eps_e"], z=v["z"],
                      dL28=v["dL"], n017=v["rho0"], k=v["k"], hmf=v["X"])
s = m.spectrum(t)
print(json.dumps({k: np.atleast_1d(s[k]).tolist() for k in ("f_peak", "nu_m", "nu_c", "nu_a")}))
'''


def run(which, path):
    out = subprocess.run([sys.executable, "-P", "-W", "ignore", "-c", SNIPPET, which],
                         env={"PYTHONPATH": str(path), "PATH": "/usr/bin:/bin"},
                         capture_output=True, text=True, check=True)
    return json.loads(out.stdout.strip().splitlines()[-1])


def main():
    with tempfile.TemporaryDirectory() as tmp:
        archive = subprocess.run(["git", "-C", str(ROOT), "archive", "f5b1b94b", "jetfit"],
                                 capture_output=True, check=True).stdout
        subprocess.run(["tar", "-x", "-C", tmp], input=archive, check=True)
        old, new = run("old", tmp), run("new", ROOT)
    import numpy as np
    worst = {k: float(np.max(np.abs(np.array(new[k]) / np.array(old[k]) - 1))) for k in old}
    for k, v in worst.items():
        print(f"{k:7s} max |new/old - 1| = {v:.2e}")
    ok = all(worst[k] < 1e-3 for k in ("f_peak", "nu_m", "nu_c"))
    print("migration equivalent for f_peak, nu_m, nu_c:", ok, "(nu_a differs: JetFit self-absorption code changed after f5b1b94b; 250129A has no radio rows)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
