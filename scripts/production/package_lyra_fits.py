#!/usr/bin/env python3
"""Package the saved structured-jet fits needed to repeat the November 2026
VEGAS exposure survey with the repaired engine. Run this ON LYRA from the
JetFit checkout that holds jetfit/results/<tag>/ (standard library only).

What it collects for each fit tag (from the archive's source_hashes.csv):
    jetfit/results/<tag>/model.toml     configuration actually fitted
    jetfit/results/<tag>/obs.csv        observations actually fitted
    jetfit/results/<tag>/best_fit.json  best-fit parameter position
    jetfit/results/<tag>/chain.npz      posterior chain (only with --with-chains)
and verifies every file against the SHA-256 recorded on 17 Nov 2026, so we know
the re-evaluation uses the same inputs. It also adds
scripts/build_powerlaw_radius_ranges.py if present (the audit scripts read it).

Default: the 7 fits whose fixed-parameter lnL moved by more than 1 in the
November survey (enough for representative validation). --all: all 15.

    python3 package_lyra_fits.py                     # 7 fits, no chains (small)
    python3 package_lyra_fits.py --all --with-chains # complete survey inputs
Output: lyra_saved_fits_<date>.zip plus a printed checksum report. Nothing is
modified in place.
"""
import argparse, datetime, hashlib, json, sys, zipfile
from pathlib import Path

MANIFEST = json.loads(r"""[
 {
  "event": "050525A",
  "fit_tag": "050525A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1",
  "model_toml_sha256": "d334b5d1c19db505fe86e4c5333e15c6cc34b04ac4214b412f0582dd3b295132",
  "obs_csv_sha256": "d28d0215d1c57cf6be9be58aa1a4155cba3f1f948ef856b9234af57e07337f6f",
  "best_fit_sha256": "d7cab511a839469e5da4c0035611c7718c7c41422872acfd2819636b9deb5dbf",
  "chain_npz_sha256": "ecd79e4a92562c3e7fe53b8d6e5c7cdcc89dec1b0106a067c3a31939702e729b"
 },
 {
  "event": "050922C",
  "fit_tag": "050922C_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1",
  "model_toml_sha256": "50f2f5cd4319b2e5e61e05893c4ca5bcd7998a6a9522c54bfd194235115a8711",
  "obs_csv_sha256": "b50e66aa81bd35523f35ef574a43f314fe008b8fb1fe366b29a3c7e84853d258",
  "best_fit_sha256": "eda5180a1eb7f2c436cbb6dd18155e974404e28183e0bc270a03fa94fa52e41c",
  "chain_npz_sha256": "418a07ba20241bee93b511410deac153e450bf49e6a6618390282b564dfbc230"
 },
 {
  "event": "080319B",
  "fit_tag": "080319B_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1",
  "model_toml_sha256": "0b03181759d8cba50bb61339517b70a8467a0cb7069b96d36b0ddd8db9ae8c91",
  "obs_csv_sha256": "6b313ca393b176dbacb1afae7ea99621d1df0cb5032cb75a98c819a23a83ff34",
  "best_fit_sha256": "0e3893a3b0640dfaaee44433534e69aa07acbbccb81783e8a084519303597089",
  "chain_npz_sha256": "47867c3887099e7ab5920a7d3f0f3434859f208c5e00308af4e5378d2e469f16"
 },
 {
  "event": "080413B",
  "fit_tag": "080413B_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2",
  "model_toml_sha256": "dd813767fc8320e7274c836efa5b6aaaca0b98968c86f3012d836b8e79237298",
  "obs_csv_sha256": "68c784ffc20aaecacb363e99dd97f2e097f421804eca52e3c9291899c759a094",
  "best_fit_sha256": "9f8dad21a6960cb90879c3616109db7672e84b9536f1566b5d13ccd8a21c3e45",
  "chain_npz_sha256": "2a1528af18eedb4a10f4780a7bcb52a7993bd4a861eccec96deacabd714c206b"
 },
 {
  "event": "090424",
  "fit_tag": "090424_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_alluv_v2",
  "model_toml_sha256": "45e12ad9c32363586e4232172fb2d9711dff9215c2dec25f43736d15dbb35a85",
  "obs_csv_sha256": "cfa49b3a54e40cb96b7f614b4630880f9a7fe086b99b50781a96c965433d1ab5",
  "best_fit_sha256": "5eeaab7316754d84c9faa1cc05fd2a98dc3ae225841b0fd96e6fe5a099853b72",
  "chain_npz_sha256": "a8346db25da4f493a550c2018eefd6046c1c53d2d0f7d42b916cd8c99da6658d"
 },
 {
  "event": "090618",
  "fit_tag": "090618_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2",
  "model_toml_sha256": "9ea5ad4cf2c99c7a7311f578cfe0337ccba66c83b66f2d2058f35f8e046e851a",
  "obs_csv_sha256": "3ee2a2a0a46f47049afc84d9cebc3ae6eb6c5689448b8cbb9bcda210c512ef06",
  "best_fit_sha256": "a480bca1d70f41b07f02c8e24af10f181d779f361525309878d83aab41c2680c",
  "chain_npz_sha256": "b7679b39a98bb8b12b2b94df702f5c9ea23f8ba48b8dcb3deaed27cd37e0712b"
 },
 {
  "event": "111228A",
  "fit_tag": "111228A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_veryfine_5temp_500x3000_v1",
  "model_toml_sha256": "b3208be2bc5788afdfb1544174b6725983744f8edc3274c5615de637c5e2d792",
  "obs_csv_sha256": "59214c5eb2d887bdcdb49af15081dd01023e2556e21c2330b0a95d9a37aef18d",
  "best_fit_sha256": "90ef96f82afcce7d22f44b9ac447ed9d79dfdea92907ea065f288e316d751e53",
  "chain_npz_sha256": "a1f18eb3c809803182a01533c869f89692dcc6cc39e82c71304b1c20fa99e925"
 },
 {
  "event": "130612A",
  "fit_tag": "130612A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_fine_5temp_500x3000_v1",
  "model_toml_sha256": "fe9063a573d6e216df79a6516b980c0aaab2281b1dbd0bfc1f37bd929526d21c",
  "obs_csv_sha256": "b3f598bf81f2ed1370cf8e66d859b56e6e50248f94cb8cf13e9cce47de89483f",
  "best_fit_sha256": "1a889f5299033ae25dfe001ada2fa1dfbaba0be13d77569c875dbdd528ce65fb",
  "chain_npz_sha256": "72b5f31eefb95db58e9f7cef92f5597fbbb308287a4738616383b70701a7f7cb"
 },
 {
  "event": "131030A",
  "fit_tag": "131030A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1",
  "model_toml_sha256": "ad2a6cbcc89613ec55da83e45f32b05ed2fe55514a6fdbb464845fc15b31b482",
  "obs_csv_sha256": "2aaac824eaaf6896e06e5b9a406f95940b6beef8c11c033ac37afb3c4dee757c",
  "best_fit_sha256": "89389a0681b9fd995bb80507f976e8bebc98e2963c098dde61cc7f893a2fb9c5",
  "chain_npz_sha256": "d926b62197bb6164ae723beea61968b42c2d5e4e2d07e3a8e733cf0821520000"
 },
 {
  "event": "140506A",
  "fit_tag": "140506A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2",
  "model_toml_sha256": "28f1d92f9caf3cd59e5794cbd73bb511b54cbf26c6a7fbf55d1666342dbb9c93",
  "obs_csv_sha256": "2ab76c879f58417f396d9f995d3428c62927e7fc32412cf851fbaf87113f9ddc",
  "best_fit_sha256": "e4cbdf04b4a8a443be9ba55ed331be44518d12864340fcd6a891ff2e945defc3",
  "chain_npz_sha256": "ca79edaf4136e082515191d8d89976b367a239d24d08d876019f4d8ce2e87842"
 },
 {
  "event": "160131A",
  "fit_tag": "160131A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1",
  "model_toml_sha256": "5ab6290a96bbb0ffc933efcb05671f8b796d26882126ab2239f3d8353acb106a",
  "obs_csv_sha256": "160a81a102126046f1853855b5f1807766ac9279d65cb4ffdb6422a2cffd354d",
  "best_fit_sha256": "59e3cc6fd1b5c91e4b1b4769459b570298d46e231d7d77ef0bd9b0a5e5e0eee4",
  "chain_npz_sha256": "fc1cfa39bff2f0ee6db2e3d1eb3d36d0588ac4773ce5df8684183cf5bcfd2795"
 },
 {
  "event": "171010A",
  "fit_tag": "171010A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_resolution_refinement_5temp_500x3000_v1",
  "model_toml_sha256": "a81239fe5dcc13b883b9b6ef0fda2059a71ede7ea6cc9f2cdcd3c252e22ee94d",
  "obs_csv_sha256": "3351a56bceb2789a1beb533b925ace9915f3ba186a1d98e39e12104285c0792c",
  "best_fit_sha256": "0b4d1d0e4efde225eb94a7982e8996a8069e0ca339551c8b1fff55dcd1dabae2",
  "chain_npz_sha256": "bf87ace90c6ffbd8d50ac11544b6d59492aaf6b7c417d73aff829c361b293823"
 },
 {
  "event": "210905A",
  "fit_tag": "210905A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_veryfine_5temp_500x3000_v1",
  "model_toml_sha256": "25647595cbb0378fde08ce2f9d5a57189ca4faefe3a9520b741e873e52bd688f",
  "obs_csv_sha256": "d0a82442c6ff5cb2c4b07b7657d1717195ddc60b2a7b4d3dc60c09ec16d757bd",
  "best_fit_sha256": "4478857b2ccbd0bb3bec4201e1d572e4e9883eaeb316a4adc456ef5a653f89ae",
  "chain_npz_sha256": "8ac23ca8e515783a7003b24c62013d900826e2e27281078f3f3f03cb8d088119"
 },
 {
  "event": "220101A",
  "fit_tag": "220101A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_highres_5temp_1000x5000_v2",
  "model_toml_sha256": "38cd0116435a15991189a5815125a0d92f69f71dbe554b71cdd2fd98b61efbe7",
  "obs_csv_sha256": "423e2137d2d0c18bc07e09d3c7ed8a4917fb87486d6087ded05ee5ed94c315c8",
  "best_fit_sha256": "af8ca96c30c6426d565779a1e12ff1cc82e8f25b74e2118b8d77335208a11b60",
  "chain_npz_sha256": "e95c3d8f9bed8fbdaa34215325b0b4232178bff5a4de7c7f6aaea5a1e9bd2973"
 },
 {
  "event": "221009A",
  "fit_tag": "221009A_core_logangle_powerlawcsm_kminus10to3_finalfinal_sthawed_fine_5temp_500x3000_v1",
  "model_toml_sha256": "c78acfd7249a7ffb3369e97108713659a13e8a55da84dd601f94f827b9a023da",
  "obs_csv_sha256": "757aa96a810149cb99e4cc4d5ec80daf2aa945fd5892b0031e38740fa195ee28",
  "best_fit_sha256": "006d340d33de9c231de1337887dfcd31b5a67752e3b5ad62f92e8ccf3a25cf11",
  "chain_npz_sha256": "a5a75b2317196c55676b22f57bd777c628ff517848d13b644d2bf2b5dc56a8af"
 }
]""")
PRIORITY = ["111228A", "090424", "160131A", "050922C", "210905A", "221009A", "220101A"]
FILES = (("model.toml", "model_toml_sha256"), ("obs.csv", "obs_csv_sha256"),
         ("best_fit.json", "best_fit_sha256"), ("chain.npz", "chain_npz_sha256"))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, default=Path("."), help="JetFit checkout root")
    ap.add_argument("--all", action="store_true", help="all 15 fits (default: 7 priority fits)")
    ap.add_argument("--with-chains", action="store_true", help="include chain.npz (large)")
    args = ap.parse_args()
    results = args.repo / "jetfit" / "results"
    wanted = MANIFEST if args.all else [m for m in MANIFEST if m["event"] in PRIORITY]
    out = Path(f"lyra_saved_fits_{datetime.date.today():%Y%m%d}.zip")
    report, problems = [], 0
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for m in wanted:
            for name, key in FILES:
                if name == "chain.npz" and not args.with_chains:
                    continue
                path = results / m["fit_tag"] / name
                if not path.exists():
                    report.append((m["event"], name, "MISSING", str(path))); problems += 1; continue
                digest = sha256(path)
                ok = digest == m[key]
                problems += not ok
                report.append((m["event"], name, "ok" if ok else "CHECKSUM DIFFERS", digest))
                z.write(path, f"jetfit/results/{m['fit_tag']}/{name}")
        extra = args.repo / "scripts" / "build_powerlaw_radius_ranges.py"
        if extra.exists():
            z.write(extra, "scripts/build_powerlaw_radius_ranges.py")
        z.writestr("PACKAGE_MANIFEST.json", json.dumps({"created": datetime.datetime.now().isoformat(),
                    "fits": wanted, "with_chains": args.with_chains, "report": report}, indent=1))
    for row in report:
        print("  ".join(row))
    print(f"\nwrote {out} ({out.stat().st_size/1e6:.1f} MB); problems: {problems}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
