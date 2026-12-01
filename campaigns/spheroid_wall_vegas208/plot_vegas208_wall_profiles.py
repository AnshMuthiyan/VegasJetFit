"""Plot the pinned q=1 wall law from one validated 2.0.8 chain.

The shaded range is the sampled last-half cold-chain spread, not a
convergence-certified physical uncertainty interval.
"""

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


PC_CM = 3.085677581491367e18
TWO_LN9_OVER3 = 2.0 * np.log(9.0) / 3.0
EXPECTED_NATIVE = {
    "8a816096e8b63dc06d05ac38b56cf5835a5e36c7d6696ab176143b4e5c95f674",
    "4bb8551a1ce68cdc36ccc760f888c714da1271f098f6e9d94e2273fb5a44127a",
}


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def density_ratio(x, omega):
    exponent = -(TWO_LN9_OVER3 / omega) * (x**3 - 1.0)
    transition = 1.0 / (1.0 + np.exp(np.clip(exponent, -500.0, 500.0)))
    return 1.0e-4 + (1.0 - 1.0e-4) * transition


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("farm", type=Path)
    parser.add_argument("event")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    farm = args.farm.resolve()
    event = args.event
    report = json.loads((farm / f"validation_{event}.json").read_text())
    if report["event"] != event or report["vegas_version"] != "2.0.8":
        raise ValueError("Independent validation report does not match this event/version")
    if report["native_sha256"] not in EXPECTED_NATIVE:
        raise ValueError("Run native binary is not a pinned official 2.0.8 build")
    case = farm / "queue" / event
    chain_path = case / "result/chain.npz"
    if sha256(chain_path) != report["chain_sha256"]:
        raise ValueError("Chain bytes differ from validated report")
    dispatch = json.loads((case / "dispatch.json").read_text())
    remote_root = Path(dispatch["command"][2]).parent.parent
    bundle = farm / Path(dispatch["command"][3]).relative_to(remote_root)
    pins = json.loads((bundle / "pins.json").read_text())
    if sha256(bundle / "pins.json") != report["bundle_pins_sha256"]:
        raise ValueError("Bundle bytes differ from validated report")
    names = [item["name"] for item in pins["fitting_parameters"]]
    indices = [names.index(name) for name in ("R_bubble", "n_bubble", "omega")]
    with np.load(chain_path, allow_pickle=False) as data:
        chain = data["chain"]
        lnprob = data["lnprob"]
    if chain.shape != (report["iterations"], 100, report["dimension"]):
        raise ValueError("Chain shape differs from validated report")
    late = chain[len(chain) // 2:]
    late_prob = lnprob[len(chain) // 2:]
    best_index = np.unravel_index(np.argmax(late_prob), late_prob.shape)
    best = late[best_index][indices]
    flat = late.reshape(-1, late.shape[-1])[:, indices]
    stride = max(1, int(np.ceil(len(flat) / 1600)))
    draws = flat[::stride]
    if not np.isfinite(draws).all() or not np.isfinite(best).all():
        raise ValueError("Selected wall coordinates are nonfinite")
    if np.any(draws[:, 2] <= 0) or best[2] <= 0:
        raise ValueError("Wall width is not positive")
    radii_pc = np.geomspace(1.0e-4, 20.0, 300)
    radius_grid_cm = radii_pc[None, :] * PC_CM
    sampled_r_cm = np.power(10.0, draws[:, 0, None])
    sampled_n = np.power(10.0, draws[:, 1, None])
    densities = sampled_n * density_ratio(radius_grid_cm / sampled_r_cm, draws[:, 2, None])
    q16, q50, q84 = np.quantile(densities, (0.16, 0.5, 0.84), axis=0)
    best_r_pc = float(10.0**best[0] / PC_CM)
    best_n = float(10.0**best[1])
    best_density = best_n * density_ratio(radii_pc / best_r_pc, best[2])
    x = np.geomspace(0.03, 3.0, 300)
    normalized = density_ratio(x[None, :], draws[:, 2, None])
    norm16, norm50, norm84 = np.quantile(normalized, (0.16, 0.5, 0.84), axis=0)
    best_normalized = density_ratio(x, best[2])

    args.out.mkdir(parents=True, exist_ok=False)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    axes[0].fill_between(radii_pc, q16, q84, color="#137d83", alpha=0.18, label="Last-half chain 16-84%")
    axes[0].loglog(radii_pc, q50, color="#137d83", lw=1.4, label="Last-half chain median")
    axes[0].loglog(radii_pc, best_density, color="#c4512d", lw=1.8, label="Highest saved posterior")
    axes[0].axvline(best_r_pc, color="#c4512d", ls="--", alpha=0.8)
    axes[0].set(xlabel="Radius (pc)", ylabel=r"Hydrogen-nuclei density (cm$^{-3}$)")
    axes[0].set_xlim(radii_pc[0], radii_pc[-1])
    axes[0].legend(fontsize=7, loc="best")
    axes[1].fill_between(x, norm16, norm84, color="#137d83", alpha=0.18)
    axes[1].semilogx(x, norm50, color="#137d83", lw=1.4)
    axes[1].semilogx(x, best_normalized, color="#c4512d", lw=1.8)
    axes[1].axvline(1, color="#c4512d", ls="--", alpha=0.8)
    axes[1].set(xlabel=r"Scaled radius $r/R_{\rm bubble}$", ylabel=r"$n(r)/n_{\rm bubble}$")
    axes[1].set_xlim(x[0], x[-1])
    for ax in axes:
        ax.set_yscale("log")
        ax.grid(alpha=0.18)
    fig.suptitle(f"GRB {event}: q=1 VEGAS 2.0.8 spherical-wall density law")
    fig.text(0.5, 0.005, "Chain spread is descriptive; mixing and prior-edge checks remain necessary. No finite outer shell edge is defined.", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 0.98))
    fig.savefig(args.out / "density_profile.pdf")
    plt.close(fig)
    summary = {
        "event": event,
        "chain_sha256": report["chain_sha256"],
        "bundle_pins_sha256": report["bundle_pins_sha256"],
        "draws": int(len(draws)),
        "selected_R_bubble_pc": best_r_pc,
        "selected_n_bubble_H_cm3": best_n,
        "selected_omega": float(best[2]),
        "convergence_note": "Last-half cold-chain spread is descriptive, not convergence-certified.",
    }
    (args.out / "density_profile.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
