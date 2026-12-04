# Reproducible structured-jet spheroidal-wall fits

This directory records the exact input bundles and Python used for the fresh
VegasAfterglow **2.0.8** wall campaign begun 26 November 2026. It is for code
sharing and independent validation; it is not an instruction to duplicate an
active farm.

## What was fit

The fitted class is `StructuredSpheroidShellVegasDylanSpectrumModel` in
`jetfit/models/structuredSpheroidShellVegasDylanSpectrum.py`. It retains the
historical `PowerlawJetVegasDylanSpectrumModel` jet, radiation, observer,
extinction, offsets, and sampler, and replaces only the medium with Ansh's
`spheroidShellVegas.py` density law. The original standalone
`SpheroidShellVegasModel` is still present in that module. The controlled
bundles here fix `log10(q)=0`, so **q=1**; they do not fit angular shape.
`n_inside/n_bubble=10^-4` is internal to the wall law. `R_bubble` is the polar
50%-contrast radius, `n_bubble` is the outer wall plateau in H cm^-3 (prior
`log10` `-6..10`), and
`omega` controls the volume-coordinate rise. These are model parameters, not
measured outer shell edges or a finite swept-up shell mass. The optional
0.01-second observer-time request anchor is the documented workaround for the
earlier time-grid request-dependence; 2.0.8 has the upstream correction, but
these inputs preserve the controlled comparison.

The ten `bundles/<event>/` trees contain `obs.csv`, `model.toml`,
`mcmc_settings.toml`, the exact 2.0.7-derived seed array, and `pins.json`.
`111228A` and `221009A` use their separately repaired **2.0.8-rescored**
seed bundles, not the earlier uncorrected arrays. `pins.json` records their
prior-run provenance and hashes; old local paths in it are provenance only.
No chains, checkpoints, credentials, native binaries, or host-local farms are
committed here.

## Exact code identity

The nine completed and validated 2.0.8 wall farms reported the same SHA-256
pins for the following sources (the tenth, `080413B`, was still in flight at
the 1 December readback):

| File | SHA-256 |
| --- | --- |
| `jetfit/models/structuredSpheroidShellVegasDylanSpectrum.py` | `f8366dd64ea53bcc8ea38bce0ae8498474df56a2051a714bb6f1704cc032e819` |
| `jetfit/models/powerlawVegas.py` | `5fedecfc8e99a046a5c9ca01750222572b37a78b79cda2b28a9605bb25e7c647` |
| `jetfit/ampy.py` | `145f819a395cc341030676ebfdcb9e6d56bd141629c25b2b8b4686a1d25bdf61` |
| `jetfit/mcmc/mcmc.py` | `f08f7690902da3bb2950bdd47a711edc964095041b402ce53b3513104e604d53` |
| `run_full_thaw_q1_208.py` | `f58e7e41e238cdb18a3e833e05317cf1dbb3691872c4bdc91b5b7a4605a17ef5` |
| `jetfit/models/spheroidShellVegas.py` | `c2a679e7e2b69d727a835b1ce6df3306aa3850921cef37be5584b0bab90d9467` |

The official 2.0.8 native library was separately pinned on each host. The
validated arm64 and x86-64 binary SHA-256 values were respectively
`8a816096e8b63dc06d05ac38b56cf5835a5e36c7d6696ab176143b4e5c95f674`
and `4bb8551a1ce68cdc36ccc760f888c714da1271f098f6e9d94e2273fb5a44127a`.
An independently installed Sycamore binary will normally have a **different**
hash even at version 2.0.8; record and validate its own native hash before
passing `--native-sha`. Do not reuse the older binary hashes as Linux pins.

## Check and pilot

Run from the repository root, with an isolated Python environment containing
VegasAfterglow 2.0.8 and the project dependencies. The repository's historical
root `requirements.txt` is not the lockfile for this campaign.

```bash
python campaigns/spheroid_wall_vegas208/verify_bundles.py
python -c 'import VegasAfterglow; print(VegasAfterglow.__version__)'
python -c 'import VegasAfterglow.VegasAfterglowC as n; print(n.__file__)'
```

The official 2.0.8 release, exact native hash, source hash, finite likelihood,
single-process memory, and elapsed time must be checked on the *actual compute
node* before a production submission. `run_full_thaw_q1_208.py --pilot`
performs a bounded five-temperature first-walker preflight to a **new** output
directory. `guard_full_thaw_q1_208.py` refuses an existing queue directory and
pins the four adapter sources plus runner; inspect its required arguments with
`--help`. Give the guard an isolated 2.0.8 site-packages path whose path includes
`vegasafterglow-2.0.8`, followed by the repository path as `--adapter`.
The separate `control/` directory preserves the 2.0.8 old-medium `080413B`
comparison, not a second wall fit.

Validation and plotting scripts are included as exact copies from the local
campaign. `prepare_*`, `repair_*`, and `build_*` are provenance/recreation
tools for the *prior* 2.0.7 seeds. They are not needed to use the pinned bundles.
`validate_vegas208_full_thaw_result.py` checks completed chain files, input
pins and dispatch evidence; passing it does **not** establish convergence or
a statistically supported wall.

## Sycamore-specific boundary

UNC's Sycamore is a Slurm-managed Red Hat Linux cluster. Its `small` partition
allows 2-192 cores and at most **five days** per job; the default `batch`
partition also has a five-day maximum but a 48-core minimum. Our current
one-host guard includes a 20-day `080413B` case and is **not** a drop-in Slurm
script. Before submitting a campaign, Ansh and Jonathan should check the
allocated partition and resources, run the pilot on a compute node, and test
checkpoint/resume across job termination within Slurm's five-day limit.
Keep outputs on an approved compute filesystem with independent archival
copies; `/hickory/users` is not backed up and UNC recommends a group project
space for collaboration. Do not run research workloads on a login node.

Jonathan needs his **own** Sycamore account, not Ansh's login. UNC's account
request asks for a UNC ONYEN and faculty sponsor; if an external collaborator
ONYEN or the request form is not available, ask `research@unc.edu` how Dan's
group should sponsor an individual account and shared project-space access.
Off-campus SSH requires UNC's VPN according to the current Sycamore guide.

- [UNC Sycamore getting started](https://help.rc.unc.edu/getting-started-on-sycamore/)
- [UNC account request](https://help.rc.unc.edu/request-a-cluster-account/)
- [UNC Sycamore partitions](https://help.rc.unc.edu/sycamore-partitions/)

The existing local farms are science pilots. Their likelihoods and source
identity can be reproduced from this package, but the nine completed chains
retain prior-bound, mixing, and posterior-predictive questions. Do not combine
2.0.7 and 2.0.8 chains or use raw maximum posterior differences as model odds.
