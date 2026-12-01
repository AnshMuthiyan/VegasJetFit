"""Prepare non-overwriting q=1 full-parameter bundles from pinned prior chains."""

import argparse
import hashlib
import json
from pathlib import Path
import tomllib

import numpy as np
import toml


ROOT = Path(__file__).resolve().parents[2]
BASE = Path(__file__).resolve().parent
MANIFEST = BASE / "controlled_15_2daa_20261118/manifest.json"
FLOOR = BASE / "density_floor1_campaign_20261120/bundles"
COLLECTOR = BASE / "wall_only_night_20261119/collector_live_20261120/state.json"
UPPER10 = BASE / "density_prior_probe_20261120/results/lyra/080413B_upper10/result/chain.npz"
REFIT160 = BASE / "density_floor1_campaign_20261120/seed_refit_160131A_lyra_v4/summary.json"
CSM_OLD = {"n017", "k"}
CSM_NEW = {"R_bubble", "q", "n_bubble", "omega"}


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def free(config):
    return [(category, item["name"], item) for category, entries in config.items()
            if isinstance(entries, list) for item in entries if "prior" in item]


def comparable(config, excluded):
    return {(category, item["name"]): (item["scale"], item.get("value"),
                                          {k: v for k, v in item.get("prior", {}).items()
                                           if k not in {"initial_guess", "initial_sigma"}})
            for category, entries in config.items() if isinstance(entries, list)
            for item in entries if item["name"] not in excluded}


def valid_chain(path, dimension):
    with np.load(path) as data:
        chain = np.asarray(data["chain"])
        score = np.asarray(data["lnprob"])
    if chain.ndim != 3 or chain.shape[2] != dimension or score.shape != chain.shape[:2]:
        raise ValueError(f"Invalid chain dimensions: {path}")
    if not np.isfinite(chain).all() or not np.isfinite(score).all():
        raise ValueError(f"Nonfinite chain: {path}")
    start = chain.shape[0] // 2
    return chain[start:].reshape(-1, dimension), score[start:].reshape(-1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--walkers", type=int, default=100)
    parser.add_argument("--temps", type=int, default=5)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    if args.walkers < 100 or args.temps < 2:
        raise ValueError("Use the historical full-campaign walker and temperature floor")

    manifest = json.loads(MANIFEST.read_text())
    collector = json.loads(COLLECTOR.read_text())["cases"]
    selected = {p.name for p in FLOOR.iterdir() if p.is_dir()}
    if len(selected) != 11:
        raise ValueError("Expected the eleven selected negative-k events")
    args.output.mkdir(parents=True, exist_ok=False)
    entries = []
    for event in sorted(selected):
        old = next(x for x in manifest["events"] if x["event"] == event)
        old_model = Path(old["old_model"])
        old_chain = old_model.parent / "chain.npz"
        model_source = FLOOR / event / "model.toml"
        old_config = tomllib.loads(old_model.read_text())
        config = tomllib.loads(model_source.read_text())
        if comparable(old_config, CSM_OLD) != comparable(config, CSM_NEW):
            raise ValueError(f"Historical non-CSM priors/fixed settings differ: {event}")
        q = next(item for item in config["model"] if item["name"] == "q")
        if q["scale"] != "log":
            raise ValueError("q must be stored in log10 units")
        q.pop("prior")
        q["value"] = 0.0
        old_free = free(old_config)
        new_free = free(config)
        old_keys = [(cat, name) for cat, name, _ in old_free]
        new_keys = [(cat, name) for cat, name, _ in new_free]
        if len(new_keys) != len(old_keys) + 1 or len(new_keys) < 10:
            raise ValueError(f"Unexpected thawed dimension: {event}")
        if sha256(old_model) != old["old_model_sha256"] or sha256(Path(old["obs"])) != old["obs_sha256"]:
            raise ValueError(f"Historical input pin drift: {event}")
        old_samples, old_scores = valid_chain(old_chain, len(old_keys))
        case = collector.get(f"linux:{event}", collector.get(f"replica:{event}"))
        if case is None or case["status"] != "validated":
            raise ValueError(f"Missing accepted wall chain: {event}")
        local = case["stages"][-1]["local"] if "stages" in case else case["receipt"]["local"]
        wall_chain = Path(local) / "result/chain.npz"
        if event == "080413B":
            wall_chain = UPPER10
        wall_samples, wall_scores = valid_chain(wall_chain, 3)
        if event == "160131A":
            audit = json.loads(REFIT160.read_text())
            finite = audit["results"][audit["best_finite_seed_index"]]
            if not np.isfinite(finite["minus_2_log_likelihood"]):
                raise ValueError("160131A has no finite in-prior seed")
            loc = finite["best"]
            fixed_wall = np.array([np.log10(loc["R_bubble"]),
                                   np.log10(loc["n_bubble"]), loc["omega"]])
        else:
            fixed_wall = None
        bundle = args.output / event
        bundle.mkdir(exist_ok=False)
        (bundle / "model.toml").write_text(toml.dumps(config))
        (bundle / "obs.csv").write_bytes(Path(old["obs"]).read_bytes())
        if sha256(Path(old["sampler"])) != old["sampler_sha256"]:
            raise ValueError(f"Historical sampler pin drift: {event}")
        (bundle / "mcmc_settings.toml").write_bytes(Path(old["sampler"]).read_bytes())
        seed = int(hashlib.sha256((event + ":full-thaw-v1").encode()).hexdigest()[:16], 16)
        rng = np.random.default_rng(seed)
        positions = np.empty((args.temps, args.walkers, len(new_keys)))
        wall_map = {"R_bubble": 0, "n_bubble": 1, "omega": 2}
        best_old = int(np.argmax(old_scores))
        best_wall = int(np.argmax(wall_scores))
        for t in range(args.temps):
            fraction = 0.8 - 0.1 * t
            good_old = np.flatnonzero(old_scores >= np.quantile(old_scores, fraction))
            good_wall = np.flatnonzero(wall_scores >= np.quantile(wall_scores, fraction))
            for w in range(args.walkers):
                oi = best_old if t == w == 0 else int(rng.choice(good_old))
                wi = best_wall if t == w == 0 else int(rng.choice(good_wall))
                for j, (category, name, item) in enumerate(new_free):
                    if name in wall_map and category == "model":
                        value = fixed_wall[wall_map[name]] if fixed_wall is not None else wall_samples[wi, wall_map[name]]
                        if fixed_wall is not None and (t or w):
                            scale = (0.025 if name == "R_bubble" else 0.06 if name == "n_bubble" else 0.0003)
                            value += rng.normal(scale=scale * (1 + 0.3 * t))
                    else:
                        value = old_samples[oi, old_keys.index((category, name))]
                    prior = item["prior"]
                    if prior["type"] == "uniform":
                        span = prior["upper"] - prior["lower"]
                        value = np.clip(value, prior["lower"] + span * 1e-6,
                                        prior["upper"] - span * 1e-6)
                    positions[t, w, j] = value
        if not np.isfinite(positions).all():
            raise ValueError(f"Invalid starting positions: {event}")
        np.save(bundle / "initial_positions.npy", positions)
        pins = {
            "event": event, "q": 1.0, "anchor_seconds": 0.01,
            "source_old_model": str(old_model), "old_chain_sha256": sha256(old_chain),
            "source_old_sampler": old["sampler"], "old_sampler_sha256": old["sampler_sha256"],
            "source_wall_chain": str(wall_chain), "wall_chain_sha256": sha256(wall_chain),
            "source_floor_model": str(model_source), "floor_model_sha256": sha256(model_source),
            "sha256": {p.name: sha256(p) for p in bundle.iterdir() if p.is_file()},
            "fitting_parameters": [{"category": cat, "name": name} for cat, name in new_keys],
            "seed_method": "top 20-60% of historical last-half correlated full-chain and validated q=1 wall-chain draws by temperature",
            "seed_caveat": "160131A uses finite in-prior v4 start, not a converged wall-only optimum" if fixed_wall is not None else None,
        }
        (bundle / "pins.json").write_text(json.dumps(pins, indent=2) + "\n")
        entries.append({"event": event, "dimension": len(new_keys), "bundle": str(bundle),
                        "pins_sha256": sha256(bundle / "pins.json")})
        print(f"PREPARED {event} ndim={len(new_keys)}", flush=True)
    (args.output / "manifest.json").write_text(json.dumps({
        "status": "prepared provisional full thaw q=1; not launched or validated",
        "source_manifest": str(MANIFEST), "source_manifest_sha256": sha256(MANIFEST),
        "events": entries,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
