"""Overlay selected q=1 density laws from validated per-event profile summaries."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_vegas208_wall_profiles import density_ratio


EVENTS = (
    "050525A",
    "050922C",
    "080319B",
    "090618",
    "111228A",
    "130612A",
    "131030A",
    "140506A",
    "221009A",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profiles", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    profiles = args.profiles.resolve()
    out = args.out.resolve()
    if out.exists():
        raise FileExistsError(f"Refusing to overwrite existing plot directory: {out}")

    values = []
    for event in EVENTS:
        record = json.loads((profiles / event / "density_profile.json").read_text())
        if record["event"] != event or len(record["chain_sha256"]) != 64:
            raise ValueError(f"Missing event or chain provenance for {event}")
        radius = float(record["selected_R_bubble_pc"])
        plateau = float(record["selected_n_bubble_H_cm3"])
        width = float(record["selected_omega"])
        if not np.isfinite((radius, plateau, width)).all() or min(radius, plateau, width) <= 0:
            raise ValueError(f"Invalid wall parameters for {event}")
        values.append(record)

    radius_pc = np.geomspace(0.003, 2.0, 700)
    fig, ax = plt.subplots(figsize=(10.7, 6.4))
    colors = plt.get_cmap("tab10").colors
    for i, record in enumerate(values):
        event = record["event"]
        midpoint = record["selected_R_bubble_pc"]
        plateau = record["selected_n_bubble_H_cm3"]
        width = record["selected_omega"]
        density = plateau * density_ratio(radius_pc / midpoint, width)
        if not np.isfinite(density).all() or np.any(density <= 0):
            raise ValueError(f"Nonfinite or nonpositive density for {event}")
        color = colors[i]
        ax.plot(radius_pc, density, lw=2, color=color,
                label=f"{event}  (R={midpoint:.3g} pc)")
        ax.scatter(midpoint, plateau * density_ratio(1.0, width), s=34,
                   color=color, edgecolors="white", linewidths=0.65, zorder=5)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(radius_pc[0], radius_pc[-1])
    ax.set_ylim(1e-4, 3e6)
    ax.set_xlabel("Radius from progenitor (pc)")
    ax.set_ylabel(r"Hydrogen-nuclei number density $n_{\rm H}$ (cm$^{-3}$)")
    ax.set_title("Nine provisional spherical-wall density profiles | VegasAfterglow 2.0.8")
    ax.grid(which="major", alpha=0.22)
    ax.grid(which="minor", alpha=0.09)
    ax.legend(loc="lower left", bbox_to_anchor=(0, -0.39), ncol=3,
              frameon=False, fontsize=9, columnspacing=1.3)
    fig.text(0.5, 0.065,
             "Circles mark fitted 50%-contrast radii. Highest saved late-chain samples; convergence not certified."
             " No outer ISM step is included.",
             ha="center", fontsize=8)
    fig.subplots_adjust(left=0.095, right=0.985, top=0.91, bottom=0.31)
    out.mkdir(parents=True)
    fig.savefig(out / "density_vs_radius.pdf")
    fig.savefig(out / "density_vs_radius.png", dpi=200)
    plt.close(fig)
    (out / "density_vs_radius_data.json").write_text(json.dumps({
        "source": str(profiles),
        "selection": "highest saved late-half log-posterior sample per validated event",
        "model": "q=1 wall law, n_inside=1e-4*n_bubble",
        "convergence_note": "Descriptive selected profiles only; no chain is certified converged.",
        "events": values,
    }, indent=2) + "\n")
    print(out / "density_vs_radius.pdf")


if __name__ == "__main__":
    main()
