import argparse
import json

from jetfit.core.preflight import run_preflight
from jetfit.core.runtime import model_identity as runtime_model_identity
from jetfit.core.runtime import unsupported_options as runtime_unsupported_options
from jetfit.core.runtime import provenance as runtime_provenance
import os
import shutil
import sys
import multiprocessing as mp
from pathlib import Path

import numpy as np

# Use a non-interactive matplotlib backend for batch runs.
os.environ.setdefault('MPLBACKEND', 'Agg')

import emcee

from jetfit.ampy import Ampy
from jetfit.core import utils
from jetfit.mcmc.parameters import (
    DEFAULT_SOURCE_EXTINCTION_MODEL,
    HOST_HI_ABSORPTION_MODELS,
    IGM_ABSORPTION_MODELS,
    SOURCE_EXTINCTION_MODELS,
    normalize_host_hi_absorption_model,
    normalize_igm_absorption_model,
    normalize_source_extinction_model,
)


def parse_args():
    """ Optional command line arguments. """
    parser = argparse.ArgumentParser(description="AMPy Parameters")
    parser.add_argument('--event',   help='Event directory name.')
    parser.add_argument('--mcmc',    help='Path to the MCMC TOML file.')
    parser.add_argument('--model',   help='Path to the model TOML file.')
    parser.add_argument('--obs',     help='Path to the input observation file.')
    parser.add_argument('--results', help='Path the the results directory.')
    parser.add_argument('--resume',  action='store_true', help='Continue from previous run?')
    parser.add_argument('--initial-positions', help='NPZ with positions and parameter_names.')
    parser.add_argument(
        '--skip-plots',
        action='store_true',
        help='Skip all plotting outputs (useful for short preflight checks).',
    )
    parser.add_argument(
        '--workers',
        type=int,
        default=None,
        help='Override worker count from mcmc settings (1 disables multiprocessing).',
    )
    parser.add_argument(
        '--start-method',
        default=os.environ.get('JETFIT_MP_START_METHOD', 'auto'),
        choices=('auto', 'fork', 'spawn', 'forkserver'),
        help='Multiprocessing start method. Default comes from JETFIT_MP_START_METHOD or auto.',
    )
    parser.add_argument(
        '--bandpass-integration',
        default='none',
        choices=('none', 'verified', 'swift_uvot'),
        help='Integrate supported photometry through verified response curves.',
    )
    parser.add_argument(
        '--bandpass-selective',
        action='store_true',
        default=None,
        help=(
            'Only bandpass-integrate filters whose response reaches x_rest >= 3.3 um^-1 '
            'at the burst redshift (redder filters stay monochromatic).'
        ),
    )
    parser.add_argument(
        '--generic-filter-policy',
        default=None,
        choices=('none', 'canonical'),
        help=(
            "Response assignment for generic labels (g, r, R, Ic, J ...). Overrides "
            "generic_filter_policy in the model TOML. 'canonical' = SDSS 2.5 m / "
            "Bessell 1990 / 2MASS standard-system approximations; 'none' keeps them "
            "monochromatic (legacy)."
        ),
    )
    parser.add_argument(
        '--production',
        action='store_true',
        help=(
            'Run the strict production preflight: refuse to start if any optical/NIR '
            'band lacks a response, bandpass integration is off, absorption settings '
            'are inconsistent, or the model is non-finite at the starting point.'
        ),
    )
    parser.add_argument(
        '--bandpass-nodes',
        type=int,
        default=16,
        help=(
            'Intrinsic-spectrum samples per supported filter; extinction uses the '
            'full response curve. Use 0 for a brute-force reference (default: 16).'
        ),
    )
    parser.add_argument(
        '--source-extinction-model',
        type=normalize_source_extinction_model,
        choices=SOURCE_EXTINCTION_MODELS,
        default=None,
        help=(
            "Override source_extinction_model from the model TOML. Choices are "
            "trotter2011 (the default for new configs) and ccm89; the short "
            "aliases trotter and ccm are accepted."
        ),
    )
    parser.add_argument(
        '--igm-absorption-model',
        type=normalize_igm_absorption_model,
        choices=IGM_ABSORPTION_MODELS,
        default=None,
        help=(
            "Override igm_absorption_model from the model TOML. Choices are "
            "none, inoue2014, and trotter2011; short aliases inoue and "
            "trotter are accepted."
        ),
    )
    parser.add_argument(
        '--host-hi-absorption-model',
        type=normalize_host_hi_absorption_model,
        choices=HOST_HI_ABSORPTION_MODELS,
        default=None,
        help=(
            "Override host_hi_absorption_model from the model TOML. Choices "
            "are none and trotter2011; trotter2011 requires nhi_host."
        ),
    )
    return parser.parse_args()


def _resolve_start_method(requested):
    """Resolve start method with macOS-friendly defaults."""
    methods = mp.get_all_start_methods()

    if requested and requested != 'auto':
        if requested not in methods:
            raise ValueError(
                f'Unsupported multiprocessing start method: {requested}. '
                f'Available: {methods}'
            )
        return requested

    if sys.platform == 'darwin':
        if 'fork' in methods:
            return 'fork'
        if 'spawn' in methods:
            return 'spawn'

    return methods[0]


def configure_multiprocessing(start_method):
    """Configure multiprocessing start method once at process startup."""
    method = _resolve_start_method(start_method)
    current = mp.get_start_method(allow_none=True)

    if current is None:
        mp.set_start_method(method)
        current = method
    elif current != method:
        print(
            f"WARNING: multiprocessing start method already set to '{current}', "
            f"requested '{method}'. Using '{current}'."
        )

    print(f"Multiprocessing start method: {current}")
    return current


def log(ampy, out_dir, *, burn_length, run_length):
    """
    Write the best parameters and sampler metadata
    to a JSON file.

    Parameters
    ----------
    ampy : Ampy
        The Ampy object.

    out_dir : str or Path
        The path to the result's directory.
    """
    nmap = -2 * ampy.mcmc.sampler.get_log_prob(flat=True).max()

    out_params = ampy.get_best_params()
    if 'extinction' in out_params and 'c2' in out_params['extinction']:
        from jetfit.mcmc.trotter_extinction import trotter_dust_prior
        ext = out_params['extinction']
        c1, rv, bh, x0, gamma = trotter_dust_prior.get_physical_dust_params(
            ext['c2'], ext
        )
        ext['c1_physical'] = float(c1)
        ext['rv_physical'] = float(rv)
        ext['bh_physical'] = float(bh)
        ext['x0_physical'] = float(x0)
        ext['gamma_physical'] = float(gamma)
    out_params['nmap'] = nmap
    out_params['mcmc'] = {
        'sampler': ampy.mcmc.sampler.name,
        'prod_len': int(run_length),
        'burn_len': int(burn_length),
        'nwalkers': ampy.mcmc.sampler.nwalkers,
        'model': ampy.mcmc.params.model,
    }
    models = getattr(ampy.mcmc, 'models', None)
    bandpass_mode = getattr(models, 'bandpass_mode', 'none')
    bandpass_nodes = getattr(models, 'bandpass_nodes', None)
    source_extinction_model = getattr(
        models,
        'source_extinction_model',
        getattr(
            ampy.mcmc.params,
            'source_extinction_model',
            DEFAULT_SOURCE_EXTINCTION_MODEL,
        ),
    )
    source_extinction_model_origin = getattr(
        ampy.mcmc.params,
        'source_extinction_model_origin',
        'legacy_unrecorded',
    )
    best_z = (out_params.get('model') or {}).get('z')
    out_params['photometry'] = {
        'bandpass_integration': bandpass_mode,
        'bandpass_nodes': (
            'full' if bandpass_nodes is None else int(bandpass_nodes)
        ),
        'bandpass_selective': bool(getattr(models, 'bandpass_selective', False)),
        'bandpass_x_threshold_inv_micron': float(
            getattr(models, 'bandpass_x_threshold', 3.3)
        ),
        'bandpass_attenuation_refinement': (
            {
                'enabled': bool(models.bandpass_refine),
                'ln_transmission_tolerance': float(models.bandpass_refine_tolerance),
                'subdivisions': int(models.bandpass_refine_subdivisions),
            }
            if hasattr(models, 'bandpass_refine') else 'unrecorded'
        ),
        'bandpass_interpolation': getattr(
            models, 'bandpass_interpolation', 'unrecorded'
        ),
        'bandpass_batched_engine_call': bool(getattr(models, 'bandpass_batch', False)),
        'bandpass_engine_grid': bool(getattr(models, 'bandpass_engine_grid', False)),
        'bandpass_node_placement': getattr(
            models, 'bandpass_node_placement', 'unrecorded'
        ),
        'bandpass_arf_edges': os.environ.get(
            'JETFIT_BANDPASS_ARF_EDGES', 'full'
        ).strip().lower(),
        # Per-band treatment at the best-fit redshift: integrated through an
        # instrument / canonical-system response, or monochromatic and why.
        'band_treatment': (
            models.bandpass_treatment(best_z)
            if hasattr(models, 'bandpass_treatment') else 'unrecorded'
        ),
        'observable': 'response_weighted_ab_equivalent_fnu',
        'source_extinction_model': source_extinction_model,
        'source_extinction_model_origin': source_extinction_model_origin,
        'igm_absorption_model': getattr(
            ampy.mcmc.params, 'igm_absorption_model', 'none'
        ),
        'igm_absorption_model_origin': getattr(
            ampy.mcmc.params,
            'igm_absorption_model_origin',
            'legacy_unrecorded',
        ),
        'host_hi_absorption_model': getattr(
            ampy.mcmc.params, 'host_hi_absorption_model', 'none'
        ),
        'host_hi_absorption_model_origin': getattr(
            ampy.mcmc.params,
            'host_hi_absorption_model_origin',
            'legacy_unrecorded',
        ),
    }

    out_params['photometry']['generic_filter_policy'] = getattr(
        models, 'generic_filter_policy', 'unrecorded')
    out_params['photometry']['host_flux_convention'] = getattr(
        models, 'host_flux_convention', 'unrecorded')
    out_params['photometry']['host_flux_convention_origin'] = getattr(
        models, 'host_flux_convention_origin', 'unrecorded')
    out_params['photometry']['filter_overrides'] = dict(
        getattr(models, 'filter_overrides', {}) or {})
    out_params['provenance'] = runtime_provenance(getattr(models, 'afg_model', None))
    preflight = getattr(ampy, '_jetfit_preflight', None)
    if isinstance(preflight, dict):
        out_params['run_class'] = preflight.get('run_class')
        out_params['preflight'] = {k: preflight.get(k) for k in ('mode', 'errors', 'warnings')}

    with open(out_dir / 'best_fit.json', "w") as f:
        json.dump(out_params, f, indent=4, default=str)  # type: ignore


PRESERVED_OUTPUTS = (
    '{event}_chain.h5', 'chain.npz', 'pt_resume_state.npz', 'best_fit.json',
    'run_provenance.json', 'initial_positions.npz',
)


def preserve_previous_outputs(results_dir, event, resume):
    """Copy existing sampler outputs to ``previous_runs/<UTC timestamp>/``.

    Returns the archive directory, or ``None`` when nothing existed. Files are
    copied with their metadata and a small manifest; the originals are left in
    place for ``--resume``.
    """
    import datetime
    import shutil

    names = [n.format(event=event) for n in PRESERVED_OUTPUTS]
    existing = [results_dir / n for n in names if (results_dir / n).exists()]
    if not existing:
        return None
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    archive = results_dir / 'previous_runs' / stamp
    archive.mkdir(parents=True, exist_ok=False)
    for path in existing:
        shutil.copy2(path, archive / path.name)
    with open(archive / 'PRESERVED.json', 'w') as handle:
        json.dump({'copied_at_utc': stamp, 'files': [p.name for p in existing],
                   'reason': 'resume' if resume else 'new run in an existing results directory'},
                  handle, indent=2)
    return archive


def plot_results(ampy, results_dir, event):
    """
    Plot the results of the MCMC run.

    This includes trace plots, corner plot, characteristic
    frequencies, light curve, jet-corrected parameters,
    spectral indices, and density profiles.

    Parameters
    ----------
    ampy : Ampy
        The completed Ampy object.

    results_dir : Path
        The path to the result's directory.

    event : str
        The event name.
    """
    # Import plotting modules lazily so no plotting/network deps are loaded
    # during compute-only runs (e.g., preflight with --skip-plots).
    from scripts.plot import diagnose
    from scripts.plot import visualize
    from scripts.plot import histogram
    from scripts.generate_postfit_products import derive_jet_energy_posterior

    params = ampy.mcmc.params
    failures = []

    def attempt(label, fn, *args, **kwargs):
        # Each product is independent: one unsupported plot (e.g. jet-angle
        # plots for a model without theta_c) must not suppress the others.
        try:
            fn(*args, **kwargs)
        except Exception as exc:
            failures.append(f"{label}: {type(exc).__name__}: {exc}")

    # Plot the lines!
    attempt('frequencies', visualize.plot_frequencies_ampy, ampy, out_dir=results_dir)
    attempt('spectrum_timeseries', visualize.plot_spectrum_timeseries_ampy,
            ampy, out_dir=results_dir, output_path=results_dir / 'spectrum_timeseries.pdf')
    # frequencies.pdf is the standard frequency diagnostic for the final
    # Share_Folder products. Do not alias or regenerate spectral_plot.* here.
    attempt('light_curve', visualize.plot_light_curve_ampy, ampy, title=f'GRB {event}',
            out_dir=results_dir)
    attempt('density_profile', visualize.plot_density_profile_ampy, ampy, out_dir=results_dir)

    # Plot the histograms!
    attempt('spectral_indices', histogram.plot_spectral_indices_ampy, ampy, out_dir=results_dir)
    attempt('jet_correction', histogram.plot_jet_correction_ampy, ampy, out_dir=results_dir)

    # Plot the MCMC diagnostics!
    def corner():
        flat_chain = ampy.mcmc.sampler.get_chain(flat=True)
        derived, _ = derive_jet_energy_posterior(flat_chain, params, str(params.model))
        diagnose.plot_corner(flat_chain, params.fitting, derived=derived, out_dir=results_dir)
    attempt('corner', corner)

    if ampy.mcmc.burn_chain is not None:
        attempt('trace_burn', diagnose.plot_trace, params, out_dir=results_dir,
                chain=ampy.mcmc.burn_chain)
    attempt('trace', diagnose.plot_trace, params, out_dir=results_dir, sampler=ampy.mcmc.sampler)
    for message in failures:
        print(f"PLOT SKIPPED -- {message}")
    return failures


def main(
    obs_path, params_path, mcmc_path, results_dir, event,
    resume=False, workers_override=None, skip_plots=False,
    initial_positions_path=None, bandpass_integration='none', bandpass_nodes=16,
    bandpass_selective=None,
    source_extinction_model=None,
    igm_absorption_model=None, host_hi_absorption_model=None,
    generic_filter_policy=None, production=False,
):
    """
    Run MCMC using AMPy.

    Parameters
    ----------
    obs_path : Path
        The path to the observation CSV file.

    params_path : Path
        The path to the model parameters TOML file.

    mcmc_path : Path
        The path to the MCMC TOML file.

    results_dir : Path
        The path to the result's directory.

    event : str
        The name of the event to model.

    resume : bool, optional, default=False
        Resume from a previous run.

    Returns
    -------
    Ampy
        The finished Ampy object.
    """
    if not os.path.exists(results_dir):
        os.makedirs(results_dir)

    # Never lose an earlier run's samples: emcee's HDF5 backend is reset on a
    # fresh run AND again after burn-in on --resume (sampler.reset()), and a
    # fresh parallel-tempered run overwrites chain.npz / pt_resume_state.npz.
    # Copy (not move, so --resume still finds its state) every existing
    # output into previous_runs/<timestamp>/ before anything writes.
    preserved = preserve_previous_outputs(Path(results_dir), event, resume)
    if preserved is not None:
        print(f"Preserved earlier outputs in {preserved}")

    # Stamp all generated figures with event + run folder for easy identification.
    run_folder = Path(results_dir).name
    os.environ['JETFIT_PLOT_EVENT_TITLE'] = f'GRB {event}'
    os.environ['JETFIT_PLOT_RUN_LABEL'] = f'GRB {event} | {run_folder}'
    print(f"DEBUG: Plot label: {os.environ['JETFIT_PLOT_RUN_LABEL']}")

    print(f"DEBUG: Multiprocessing method: {mp.get_start_method(allow_none=True)}")
    print(f"DEBUG: Number of CPUs: {mp.cpu_count()}")

    # Create the AMPy object
    print(f"DEBUG: Creating Ampy object...")
    print(f"  obs_path: {obs_path}")
    print(f"  params_path: {params_path}")
    ampy = Ampy(
        obs_path,
        params_path,
        bandpass_integration=bandpass_integration,
        bandpass_nodes=bandpass_nodes,
        bandpass_selective=bandpass_selective,
        source_extinction_model=source_extinction_model,
        igm_absorption_model=igm_absorption_model,
        host_hi_absorption_model=host_hi_absorption_model,
        generic_filter_policy=generic_filter_policy,
    )
    print(f"DEBUG: Ampy object created successfully!")
    print(
        "  source_extinction_model: "
        f"{ampy.mcmc.params.source_extinction_model} "
        f"({ampy.mcmc.params.source_extinction_model_origin})"
    )
    print(
        "  hydrogen_absorption: "
        f"IGM={ampy.mcmc.params.igm_absorption_model} "
        f"({ampy.mcmc.params.igm_absorption_model_origin}), "
        f"host_HI={ampy.mcmc.params.host_hi_absorption_model} "
        f"({ampy.mcmc.params.host_hi_absorption_model_origin})"
    )

    initial_positions = None
    if initial_positions_path is not None:
        seed_path = Path(initial_positions_path)
        with np.load(seed_path, allow_pickle=False) as data:
            initial_positions = np.asarray(data['positions'], dtype=float)
            seed_names = [str(name) for name in data['parameter_names']]
        fitting_names = [param.name for param in ampy.mcmc.params.fitting]
        if seed_names != fitting_names:
            raise ValueError(f'Initial-position parameters do not match: {seed_names} != {fitting_names}')
        shutil.copy2(seed_path, results_dir / 'initial_positions.npz')
        print(f"DEBUG: Using posterior-informed initial positions: {seed_path}")

    # Preflight and provenance (written before sampling so a failed or killed
    # run still records what it was configured to compute).
    reference_theta = None
    if initial_positions is not None:
        reference_theta = np.asarray(initial_positions).reshape(-1, len(ampy.mcmc.params.fitting))[0]
    else:
        try:
            reference_theta = np.asarray(
                [p.prior.initial_guess for p in ampy.mcmc.params.fitting], dtype=float)
        except Exception:
            reference_theta = None
    preflight_report = run_preflight(
        ampy.mcmc.models, ampy.mcmc.params,
        mode='production' if production else 'legacy',
        reference_theta=reference_theta,
    )
    identity = runtime_model_identity(ampy.mcmc.models.afg_model)
    print(f"MODEL: configured {identity['configured_model']} -> evaluates "
          f"{identity['effective_spectrum']}")
    if identity.get('name_matches_spectrum') is False:
        print("MODEL WARNING: the configured class name does not describe the spectrum "
              "this engine evaluates (recorded in run_provenance.json).")
    for option, record in runtime_unsupported_options().items():
        if record['nondefault_requested_but_not_applied']:
            print(f"VEGAS OPTION NOT APPLIED: {option}={record['requested_values']} requested; "
                  f"VegasAfterglow does not implement it. Effective: {record['effective_behaviour']}")
    for message in preflight_report['warnings']:
        print(f"PREFLIGHT WARNING: {message}")
    for message in preflight_report['errors']:
        print(f"PREFLIGHT ERROR (legacy mode, not enforced): {message}")
    ampy._jetfit_preflight = preflight_report
    with open(Path(results_dir) / 'run_provenance.json', 'w') as handle:
        json.dump({'provenance': runtime_provenance(ampy.mcmc.models.afg_model),
                   'preflight': preflight_report},
                  handle, indent=2, default=str)

    # Prepare the MCMC run
    print(f"DEBUG: Preparing MCMC run...")
    mcmc_params = utils.MCMCSettingsReader(mcmc_path)
    sampler_name = mcmc_params.data['sampler']['name']
    print(f"DEBUG: Sampler: {sampler_name}")
    workers = (
        mcmc_params.workers
        if workers_override is None
        else max(1, int(workers_override))
    )

    sampler_kw, run_kw = {}, {}
    checkpoint_path = None
    checkpoint_interval = int(getattr(mcmc_params, 'checkpoint_interval', 0) or 0)

    # Output progress bar and save samples in real-time
    if sampler_name == 'ensemble':
        run_kw['progress'] = True

        backend = emcee.backends.HDFBackend(str(results_dir / f'{event}_chain.h5'))
        if not resume:
            backend.reset(mcmc_params.num_walkers, len(ampy.mcmc.params.fitting))
        sampler_kw['backend'] = backend
    elif sampler_name == 'parallel_tempered':
        checkpoint_path = results_dir / 'pt_resume_state.npz'

    # Run the MCMC routine
    print(f"DEBUG: Starting MCMC run...")
    print(f"  nwalkers: {mcmc_params.num_walkers}")
    print(f"  iterations: {mcmc_params.run_length}")
    print(f"  burn: {mcmc_params.burn_length}")
    print(f"  workers: {workers}")
    if checkpoint_path is not None:
        print(f"  checkpoint: {checkpoint_path}")
        print(f"  checkpoint interval: {checkpoint_interval}")
    
    try:
        ampy.run_mcmc(
            nwalkers=mcmc_params.num_walkers,
            iterations=mcmc_params.run_length,
            burn=mcmc_params.burn_length,
            sampler=sampler_name,
            workers=workers,
            ntemps=mcmc_params.ntemps,
            run_kw=run_kw,
            sampler_kw=sampler_kw,
            resume=resume,
            checkpoint_path=checkpoint_path,
            checkpoint_interval=checkpoint_interval,
            initial_positions=initial_positions,
        )
        print(f"DEBUG: MCMC run completed successfully!")
    except Exception as e:
        print(f"DEBUG: MCMC run FAILED with error:")
        print(f"  {type(e).__name__}: {e}")
        import traceback
        traceback.print_exc()
        raise

    # ptemcee does not support backend like emcee
    if sampler_name == 'parallel_tempered':
        ampy.mcmc.sampler.save(results_dir / 'chain.npz')

    # Log the best fit results and some metadata
    log(
        ampy,
        results_dir,
        burn_length=mcmc_params.burn_length,
        run_length=mcmc_params.run_length,
    )

    # Plot some things. Plotting is post-processing: a failure here must not
    # discard or mask a finished fit (chains and best_fit.json are already written).
    if not skip_plots:
        try:
            plot_results(ampy, results_dir, event)
        except Exception as exc:
            print(f"PLOTTING FAILED (fit outputs are complete and saved): {type(exc).__name__}: {exc}")

    return ampy


if __name__ == "__main__":
    args = parse_args()
    configure_multiprocessing(args.start_method)

    sub_dir = 'grbs'

    # Specify the event to run
    if args.event is None:
        event_name = '080413B'
    else:
        event_name = args.event

    results_path = (
        Path(args.results)
        if args.results is not None
        else utils.get_results_path() / event_name
    )

    # Run AMPy
    main(
        **{
            'event':
                event_name,

            'mcmc_path':
                Path(args.mcmc)
                if args.mcmc is not None
                else utils.get_mcmc_settings_path(),

            'params_path':
                Path(args.model)
                if args.model is not None
                else utils.get_event_path(sub_dir, event_name) / 'parameters.toml',

            'obs_path':
                Path(args.obs)
                if args.obs is not None
                else utils.get_input_csv_path(sub_dir, event_name),

            'results_dir':
                results_path,

            'resume':
                bool(args.resume),

            'workers_override':
                args.workers,

            'skip_plots':
                bool(args.skip_plots),

            'initial_positions_path':
                Path(args.initial_positions) if args.initial_positions is not None else None,

            'bandpass_integration':
                args.bandpass_integration,

            'bandpass_nodes':
                args.bandpass_nodes,

            'bandpass_selective':
                args.bandpass_selective,

            'source_extinction_model':
                args.source_extinction_model,

            'igm_absorption_model':
                args.igm_absorption_model,

            'host_hi_absorption_model':
                args.host_hi_absorption_model,

            'generic_filter_policy':
                args.generic_filter_policy,

            'production':
                bool(args.production),
        }
    )
    print(results_path)
