"""Descriptive summaries and figures from independently validated 2.0.8 wall chains.

This does not establish convergence, posterior predictive adequacy, or model odds.
"""

import argparse
import csv
import json
from pathlib import Path
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from emcee.autocorr import integrated_time


PC_CM = 3.085677581491367e18
PARAMETERS = ("R_bubble", "n_bubble", "omega")
QUANTILES = (0.16, 0.50, 0.84)


def find_validated(campaign):
    found = {}
    for report_path in sorted(campaign.glob("results_*_vegas208/*/validation_*.json")):
        report = json.loads(report_path.read_text())
        event = report["event"]
        if event in found:
            raise ValueError(f"Duplicate validated event {event}: {found[event][0]} and {report_path}")
        found[event] = (report_path, report)
    return found


def summarize(report_path, report):
    farm = report_path.parent
    event = report["event"]
    queue_case = farm / "queue" / event
    dispatch = json.loads((queue_case / "dispatch.json").read_text())
    remote_root = Path(dispatch["command"][2]).parent.parent
    bundle = farm / Path(dispatch["command"][3]).relative_to(remote_root)
    pins = json.loads((bundle / "pins.json").read_text())
    names = [item["name"] for item in pins["fitting_parameters"]]
    indexes = {name: names.index(name) for name in PARAMETERS}
    model = tomllib.loads((bundle / "model.toml").read_text())
    fixed_q = [item for item in model["model"] if item["name"] == "q"]
    if len(fixed_q) != 1 or fixed_q[0].get("scale") != "log" or fixed_q[0].get("value") != 0.0:
        raise ValueError(f"{event}: fixed log10(q)=0 pin absent")
    with np.load(queue_case / "result/chain.npz", allow_pickle=False) as data:
        chain = data["chain"][:, :, [indexes[name] for name in PARAMETERS]]
    if chain.shape[0] != report["iterations"] or chain.shape[1] != 100:
        raise ValueError(f"{event}: unexpected chain shape {chain.shape}")
    late = chain[len(chain) // 2:].reshape(-1, 3)
    early = chain[:len(chain) // 2].reshape(-1, 3)
    intervals = np.quantile(late, QUANTILES, axis=0)
    early_median = np.median(early, axis=0)
    bounds = ((16.5, 19.5), (-6.0, 10.0), (0.001, 0.5))
    edge = []
    for j, (low, high) in enumerate(bounds):
        band = 0.05 * (high - low)
        edge.append(float(np.mean((late[:, j] < low + band) | (late[:, j] > high - band))))
    block = 100
    nblock = len(chain) // block
    trace = np.median(chain[:nblock * block].reshape(nblock, block * 100, 3), axis=1)
    tau = np.asarray(integrated_time(chain, tol=0, quiet=True), dtype=float)
    return {
        "event": event,
        "host": report["host"],
        "path": str(farm),
        "elapsed_hours": report["dispatch_elapsed_s"] / 3600,
        "iterations": report["iterations"],
        "dimension": report["dimension"],
        "median": intervals[1].tolist(),
        "q16": intervals[0].tolist(),
        "q84": intervals[2].tolist(),
        "early_late_median_shift": (intervals[1] - early_median).tolist(),
        "near_prior_edge_fraction": edge,
        "integrated_autocorrelation_steps": tau.tolist(),
        "chain_length_over_50_tau": (len(chain) / (50 * tau)).tolist(),
        "autocorrelation_note": "emcee ensemble estimate is only a stationarity screen; drifting/multimodal ensembles invalidate a convergence claim",
        "trace_block_iterations": block,
        "trace_medians": trace.tolist(),
        "chain_sha256": report["chain_sha256"],
    }


def write_csv(rows, path):
    fields = ["event", "host", "elapsed_hours", "iterations", "dimension"]
    for name in ("log10_R_cm", "log10_n_cm3", "omega"):
        fields += [f"{name}_q16", f"{name}_median", f"{name}_q84", f"{name}_early_late_shift", f"{name}_edge_fraction", f"{name}_tau_steps", f"{name}_n_over_50tau"]
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            item = {key: row[key] for key in fields[:5]}
            for j, name in enumerate(("log10_R_cm", "log10_n_cm3", "omega")):
                item[f"{name}_q16"] = row["q16"][j]
                item[f"{name}_median"] = row["median"][j]
                item[f"{name}_q84"] = row["q84"][j]
                item[f"{name}_early_late_shift"] = row["early_late_median_shift"][j]
                item[f"{name}_edge_fraction"] = row["near_prior_edge_fraction"][j]
                item[f"{name}_tau_steps"] = row["integrated_autocorrelation_steps"][j]
                item[f"{name}_n_over_50tau"] = row["chain_length_over_50_tau"][j]
            writer.writerow(item)


def plot_intervals(rows, path):
    fig, axes = plt.subplots(1, 3, figsize=(13, max(5, 0.47 * len(rows) + 1.4)), sharey=True)
    labels = ["R_bubble (pc)", "n_bubble (H nuclei cm$^{-3}$)", "omega"]
    colors = plt.cm.tab20(np.linspace(0, 1, len(rows)))
    for j, ax in enumerate(axes):
        for i, row in enumerate(rows):
            vals = np.array([row["q16"][j], row["median"][j], row["q84"][j]])
            if j == 0:
                vals = 10**vals / PC_CM
            elif j == 1:
                vals = 10**vals
            ax.plot(vals[[0, 2]], [i, i], lw=2, color=colors[i])
            ax.plot(vals[1], i, "o", color=colors[i], ms=5)
        ax.set_xlabel(labels[j])
        ax.grid(alpha=0.2)
        if j < 2:
            ax.set_xscale("log")
        ax.invert_yaxis()
    axes[0].set_yticks(range(len(rows)), [row["event"] for row in rows])
    fig.suptitle("VEGAS 2.0.8, q = 1: last-half chain quantiles (not convergence-certified)")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_shapes(rows, path):
    fig, ax = plt.subplots(figsize=(9, 5.6))
    x = np.linspace(0.4, 1.7, 400)
    colors = plt.cm.tab20(np.linspace(0, 1, len(rows)))
    for row, color in zip(rows, colors):
        omega = row["median"][2]
        z = np.clip(-(2 * np.log(9) / (3 * omega)) * (x**3 - 1), -700, 700)
        shape = 1e-4 + (1 - 1e-4) / (1 + np.exp(z))
        ax.plot(x, shape, label=f"{row['event']}  w={omega:.3f}", color=color, lw=1.8)
    ax.axvline(1, color="0.4", ls="--", lw=1)
    ax.set(xlabel="r / R_bubble", ylabel="n(r) / n_bubble", ylim=(0, 1.05))
    ax.grid(alpha=0.2)
    ax.legend(ncol=2, fontsize=8)
    ax.set_title("Fitted median spherical wall shapes; model equation, not hydro profiles")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_stability(rows, path):
    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    labels = ["log$_{10}$ R_bubble [cm]", "log$_{10}$ n_bubble [cm$^{-3}$]", "omega"]
    colors = plt.cm.tab20(np.linspace(0, 1, len(rows)))
    for row, color in zip(rows, colors):
        trace = np.asarray(row["trace_medians"])
        x = np.arange(len(trace)) * row["trace_block_iterations"] + row["trace_block_iterations"] / 2
        for j, ax in enumerate(axes):
            ax.plot(x, trace[:, j], color=color, lw=1.2, label=row["event"] if j == 0 else None)
    for j, ax in enumerate(axes):
        ax.set_ylabel(labels[j])
        ax.grid(alpha=0.2)
    axes[0].legend(ncol=5, fontsize=7)
    axes[-1].set_xlabel("Production iteration (100-step ensemble-median blocks)")
    fig.suptitle("Cold-chain drift screen only; blocks and walkers are correlated")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--expect", type=int, default=0)
    args = parser.parse_args()
    found = find_validated(args.campaign)
    if args.expect and len(found) != args.expect:
        raise ValueError(f"Expected {args.expect} validated chains, found {len(found)}")
    args.out.mkdir(parents=True, exist_ok=False)
    rows = [summarize(*found[event]) for event in sorted(found)]
    write_csv(rows, args.out / "wall_chain_summary.csv")
    (args.out / "wall_chain_summary.json").write_text(json.dumps(rows, indent=2) + "\n")
    plot_intervals(rows, args.out / "parameter_intervals.pdf")
    plot_shapes(rows, args.out / "normalized_wall_shapes.pdf")
    plot_stability(rows, args.out / "chain_stability.pdf")
    print(f"Summarized {len(rows)} validated chains in {args.out}")


if __name__ == "__main__":
    main()
