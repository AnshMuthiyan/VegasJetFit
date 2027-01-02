import copy
import math
import os
import multiprocessing as mp
from contextlib import contextmanager, nullcontext
from pathlib import Path

import emcee
import numpy as np
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from scipy.interpolate import CubicSpline

from jetfit.core import utils
from jetfit.core.bandpass import (
    C_ANGSTROM_PER_SECOND,
    X_INTEGRATION_THRESHOLD_INV_MICRON,
    get_bandpass,
    normalize_generic_filter_policy,
    resolve_response,
    quantile_nodes,
    refine_photon_cells,
    requires_bandpass_integration,
    response_source,
)
from jetfit.core.hydrogen_absorption import (
    LYMAN_ALPHA_ANGSTROM,
    hydrogen_step_wavelengths,
    hydrogen_transmission,
)
from jetfit.mcmc.trotter_extinction import (
    TROTTER_X_MAX_INV_MICRON,
    TROTTER_X_MIN_INV_MICRON,
    trotter_dust_prior,
    trotter_source_attenuation,
)
from jetfit.mcmc.parameters import (
    normalize_host_hi_absorption_model,
    normalize_igm_absorption_model,
    normalize_source_extinction_model,
)
from jetfit.models.trotter_lyman_alpha import TrotterIGMPrior


# Trotter's per-filter IGM scatter prior (Eq. 3.45). Since the 2026-10 team
# decision the trotter2011 IGM is evaluated continuously in wavelength and the
# per-filter delta_igm_* parameters are rejected at configuration time, so
# this prior never receives parameters; it is kept for log_prior_fn's
# existing call (returns 0 when there are no delta_igm_* keys).
trotter_igm_prior = TrotterIGMPrior()

# Compatibility shim for older ptemcee releases on modern NumPy.
if not hasattr(np, 'float'):
    np.float = float  # type: ignore[attr-defined]

try:
    import ptemcee
except ImportError:
    # ptemcee is required if using parallel tempering
    pass


"""
MCMC framework for modeling afterglow light curves.

This module provides two adapters for the parallel tempered
sampler from ``ptemcee`` [1]_ and the ensemble sampler from
``emcee`` [2]_. 

The ``MCMC`` class can be used directly, but it is strongly
recommended to use the ``Ampy`` class instead. 

Notes
-----
Multiprocessing vs. Multithreading:

    When running MCMC sampling, you can parallelize likelihood
    (or posterior) evaluations in two ways:

    1. Multithreading
       - Threads share the same memory space and interpreter instance.
       - Low overhead for spawning and switching threads (i.e., fast!).
       - Requires Python v3.13 with free-threading enabled
       - Most libraries do not support multithreading yet.

    2. Multiprocessing
        - Each process has its own Python interpreter and memory space.
        - Bypasses the GIL entirely, enabling true parallelism on multiple cores.
        - Higher overhead to start processes and to pass data (i.e., slow!).
        - Useful if likelihood takes > ~1s and has dependencies that require the GIL.

The implementation for both is built into the ``MCMC`` class. Simply
specify the executor and number of workers. However, it is up to the
user to determine whether parallelization will actually be beneficial.

References
----------
.. [1] https://arxiv.org/abs/1501.05823

.. [2] https://arxiv.org/abs/1202.3665
"""


def get_pool_context(workers=None, executor='process'):
    """
    If ``executor==process`` and ``workers>1``:
        Returns a multiprocessing-based pool context (preferred),
        with ``ProcessPoolExecutor`` as a fallback.

        Since processes need to load everything into memory, this
        should only be used if the likelihood calculation takes
        about one-second or more to calculate.

    If ``executor==thread`` and ``workers>1``:
        Returns ``ThreadPoolExecutor(max_workers=workers)``.

        Note that unless a free-threaded Python is installed,
        multithreading will not yield any benefits. Even if a
        no-GIL Python version is used, the performance increase
        depends  on the likelihood implementation.

        Pure Python implementations will see a large performance
        increase. If the likelihood uses Cython, then it depends
        on how the code is compiled and optimized.

    Parameters
    ----------
    workers : int, optional, default=None
        The max number of workers.

    executor : str, optional, default='process'
        See above docstring for details. Must be ``process``
        or ``thread``.

    Returns
    -------
    ``ProcessPoolExecutor`` or ``ThreadPoolExecutor`` or ``nullcontext``
        The pool context manager.
    """
    if workers and workers > 1:

        if executor == 'process':
            try:
                return _multiprocessing_pool_context(workers)
            except Exception as exc:
                print(
                    "[get_pool_context] Failed to create multiprocessing pool "
                    f"({type(exc).__name__}: {exc}). Trying ProcessPoolExecutor."
                )

            try:
                pool = ProcessPoolExecutor(max_workers=workers)
                _verify_pool_workers(pool, workers)
                return pool
            except Exception as exc:
                print(
                    "[get_pool_context] Failed to create process pool "
                    f"({type(exc).__name__}: {exc}). Falling back to serial."
                )
                return nullcontext(None)

        if executor == 'thread':
            return ThreadPoolExecutor(max_workers=workers)

    return nullcontext(None)


def _pool_pid(_):
    """Return worker PID; used to verify pool fan-out."""
    return os.getpid()


def _verify_pool_workers(pool, workers):
    """
    Probe a pool by mapping a trivial task and reporting unique worker PIDs.

    This provides a runtime sanity check that process-based parallelization
    is actually active.
    """
    if os.environ.get('JETFIT_POOL_PROBE', '1') != '1':
        return

    tasks = max(int(workers) * 2, 2)
    try:
        pids = list(pool.map(_pool_pid, range(tasks)))
        unique = sorted(set(int(pid) for pid in pids))
        print(
            f"[get_pool_context] Active worker processes: "
            f"{len(unique)}/{workers} (pids={unique})"
        )
    except Exception as exc:
        print(
            "[get_pool_context] Worker verification failed "
            f"({type(exc).__name__}: {exc})."
        )


@contextmanager
def _multiprocessing_pool_context(workers):
    """
    Build a multiprocessing pool using the configured start method.

    Compared to ProcessPoolExecutor, multiprocessing.Pool is more robust
    on some macOS/sandboxed environments.
    """
    ctx = mp.get_context()
    start_method = ctx.get_start_method()
    print(
        "[get_pool_context] Using multiprocessing.Pool "
        f"(workers={workers}, start_method={start_method})"
    )

    pool = ctx.Pool(processes=int(workers))
    try:
        _verify_pool_workers(pool, workers)
        yield pool
    finally:
        pool.close()
        pool.join()


class PTSampler:
    """
    Provides an API adapter that matches ``emcee``.

    Parallel tempering in ``emcee`` stopped receiving
    support and was removed from official releases.

    Using the latest version of ``emcee`` that supports
    the PTSampler forces users to use very old packages
    that the PTSampler depends on.

    There is a community developed version called ``ptemcee``.
    However, the authors stopped maintaining it years ago.

    This class aims to provide an API that matches ``emcee``.
    Methods are only added on an as-needed basis and are by
    no means complete.

    Parameters
    ----------
    ntemps : int
        The number of temperatures.

    nwalkers : int
        The number of walkers.

    ndim : int
        The number of fitting dimensions.

    log_like, log_prior
        The log likelihood and log prior methods.

    log_l_args, log_p_args : array_like, optional
        The log likelihood and log prior arguments.

    log_l_kwargs, log_p_kwargs : array_like, optional
        The log likelihood and log prior kwargs.

    pool : optional
        An object with a ``map`` method that follows the
        same calling sequence as emcee's built-in ``map``
        function. This is generally used to compute the
        log-probabilities in parallel.

    kwargs
        Any kwargs accepted by ``ptemcee.Sampler``.
    """
    name = 'parallel_tempered'

    def __init__(
        self, ntemps, nwalkers, ndim, log_like, log_prior,
        log_l_args=(), log_p_args=(), log_l_kwargs=(), log_p_kwargs=(),
        pool=None, **kwargs
    ):
        # Keep constructor state so reset() can rebuild robustly across ptemcee variants.
        self._ctor = {
            'ntemps': ntemps,
            'nwalkers': nwalkers,
            'ndim': ndim,
            'log_like': log_like,
            'log_prior': log_prior,
            'log_l_args': tuple(log_l_args),
            'log_p_args': tuple(log_p_args),
            'log_l_kwargs': dict(log_l_kwargs),
            'log_p_kwargs': dict(log_p_kwargs),
            'pool': pool,
            'kwargs': dict(kwargs),
        }

        # Initialize the sampler
        self._sampler = self._new_sampler()
        self._chain = None
        self._iteration = 0
        self._temp0_chain_override = None
        self._temp0_logprob_override = None

        self._ndim = ndim
        self._ntemps = ntemps
        self._nwalkers = nwalkers
        self._legacy_chain_api = callable(getattr(self._sampler, 'chain', None))

    def _new_sampler(self):
        """Create ptemcee sampler for either legacy or current API."""
        c = self._ctor

        # Newer ptemcee API (e.g. exposes default_beta_ladder).
        if hasattr(ptemcee, 'default_beta_ladder'):
            return ptemcee.Sampler(
                c['nwalkers'],
                c['ndim'],
                c['log_like'],
                c['log_prior'],
                ntemps=c['ntemps'],
                pool=c['pool'],
                loglargs=list(c['log_l_args']),
                logpargs=list(c['log_p_args']),
                loglkwargs=dict(c['log_l_kwargs']),
                logpkwargs=dict(c['log_p_kwargs']),
                **c['kwargs'],
            )

        # Legacy ptemcee API.
        mapper = c['pool'].map if c['pool'] is not None else map
        return ptemcee.Sampler(
            c['nwalkers'],
            c['ndim'],
            c['log_like'],
            c['log_prior'],
            c['log_l_args'],
            c['log_p_args'],
            c['log_l_kwargs'],
            c['log_p_kwargs'],
            ptemcee.make_ladder(c['ndim'], c['ntemps']),
            mapper=mapper,
            **c['kwargs'],
        )

    @property
    def sampler(self):
        return self._sampler

    @property
    def chain(self):
        return self._chain

    @property
    def iteration(self):
        return self._iteration

    @property
    def ntemps(self):
        return self._ntemps

    @property
    def nwalkers(self):
        return self._nwalkers

    @property
    def ndim(self):
        return self._ndim

    @property
    def acor(self):
        return self.get_autocorr_time()

    @property
    def acceptance_fraction(self):
        if self._legacy_chain_api:
            return self.chain.jump_acceptance_ratio[0]
        return self.sampler.acceptance_fraction[0]

    @property
    def swap_acceptance_fraction(self):
        if self._legacy_chain_api:
            return self.chain.swap_acceptance_ratio[0]
        return self.sampler.tswap_acceptance_fraction[0]

    @property
    def lnprobability(self):
        return self.get_log_prob()

    def run_mcmc(self, x0, iterations, **kwargs):
        """
        Perform MCMC sampling.

        Parameters
        ----------
        x0 : np.ndarray
            The initial position vector.

        iterations : int
            The number of steps to run.

        kwargs
            Any kwargs accepted by ``ptemcee.Chain``.

        Returns
        -------
        np.ndarray with shape [ntemps, nwalkers, ndim]
            The last samples.
        """
        if self._legacy_chain_api:
            self._chain = self.sampler.chain(x0, **kwargs)
            self._chain.run(iterations)
            self._iteration = self._chain.length
            return self.chain.x[-1]

        self.sampler.run_mcmc(x0, iterations=iterations, **kwargs)
        self._chain = self.sampler
        self._iteration = int(self.sampler.time)
        return self.sampler.chain[:, :, -1, :]

    def reset(self):
        """
        Overwrites the sampler with a new one.

        There's no reset method in ``ptemcee`` that I'm aware
        of. Overwriting with a new sampler is safer than
        attempting to reset attributes individually.
        """
        self._sampler = self._new_sampler()
        self._legacy_chain_api = callable(getattr(self._sampler, 'chain', None))
        self._chain = None
        self._iteration = 0
        self._temp0_chain_override = None
        self._temp0_logprob_override = None

    def save(self, path):
        """
        Saves the chain and log posterior to ``path``.

        To load the data, do: data = np.load(path)
        To access the chain, do: data['chain']

        Parameters
        ----------
        path : str
            The path to save the file.
        """
        chain = (
            self._temp0_chain_override
            if self._temp0_chain_override is not None
            else self.get_chain()
        )
        lnprob = (
            self._temp0_logprob_override
            if self._temp0_logprob_override is not None
            else self.get_log_prob()
        )
        np.savez(path, chain=chain, lnprob=lnprob, betas=self.sampler.betas)

    def set_temp0_overrides(self, chain, log_prob):
        """
        Override the temperature-0 chain/log-prob arrays.

        Used when resuming ``parallel_tempered`` from checkpoints so the final
        outputs include both pre-resume and post-resume samples.
        """
        if chain is None or log_prob is None:
            self._temp0_chain_override = None
            self._temp0_logprob_override = None
            return

        chain = np.asarray(chain)
        log_prob = np.asarray(log_prob)

        if chain.ndim != 3:
            raise ValueError('Temp-0 chain override must have shape [steps, walkers, ndim].')
        if log_prob.ndim != 2:
            raise ValueError('Temp-0 log-prob override must have shape [steps, walkers].')
        if chain.shape[:2] != log_prob.shape:
            raise ValueError('Temp-0 chain/log-prob override shapes are inconsistent.')

        self._temp0_chain_override = np.array(chain, copy=True)
        self._temp0_logprob_override = np.array(log_prob, copy=True)
        self._iteration = int(chain.shape[0])

    def save_resume_state(
        self, path, completed_iterations, target_iterations=None,
        chain=None, lnprob=None, phase='production',
        burn_completed_iterations=None, burn_target_iterations=None,
    ):
        """
        Save resume state for ``parallel_tempered``.

        The saved chain/log-prob are temperature-0 (the posterior chain used by
        current analysis/plotting), while ``last_pos`` retains all temperatures
        needed to continue sampling.
        """
        state_path = Path(path)
        state_path.parent.mkdir(parents=True, exist_ok=True)

        if chain is None:
            chain = (
                self._temp0_chain_override
                if self._temp0_chain_override is not None
                else self.get_chain()
            )
        if lnprob is None:
            lnprob = (
                self._temp0_logprob_override
                if self._temp0_logprob_override is not None
                else self.get_log_prob()
            )

        save_kw = {
            'chain': chain,
            'lnprob': lnprob,
            'last_pos': self.get_last_sample(),
            'completed_iterations': int(completed_iterations),
            'betas': self.sampler.betas,
            'phase': str(phase),
        }
        if target_iterations is not None:
            save_kw['target_iterations'] = int(target_iterations)
        if burn_completed_iterations is not None:
            save_kw['burn_completed_iterations'] = int(burn_completed_iterations)
        if burn_target_iterations is not None:
            save_kw['burn_target_iterations'] = int(burn_target_iterations)

        np.savez(state_path, **save_kw)

    @staticmethod
    def load_resume_state(path):
        """ Load ``parallel_tempered`` resume state from ``path``. """
        state_path = Path(path)
        with np.load(state_path, allow_pickle=False) as data:
            required = ('chain', 'lnprob', 'last_pos')
            missing = [k for k in required if k not in data.files]
            if missing:
                raise ValueError(
                    f'{state_path} is missing required resume keys: {missing}'
                )

            chain = np.array(data['chain'], copy=True)
            lnprob = np.array(data['lnprob'], copy=True)
            last_pos = np.array(data['last_pos'], copy=True)

            if chain.ndim != 3:
                raise ValueError(
                    f'{state_path} chain has unexpected shape {chain.shape}; '
                    'expected [steps, walkers, ndim].'
                )
            if lnprob.ndim != 2:
                raise ValueError(
                    f'{state_path} lnprob has unexpected shape {lnprob.shape}; '
                    'expected [steps, walkers].'
                )
            if chain.shape[:2] != lnprob.shape:
                raise ValueError(
                    f'{state_path} has inconsistent chain/log-prob shapes: '
                    f'{chain.shape} vs {lnprob.shape}.'
                )
            if last_pos.ndim != 3:
                raise ValueError(
                    f'{state_path} last_pos has unexpected shape {last_pos.shape}; '
                    'expected [ntemps, walkers, ndim].'
                )

            if 'completed_iterations' in data.files:
                completed_iterations = int(data['completed_iterations'])
            else:
                completed_iterations = int(chain.shape[0])

            target_iterations = None
            if 'target_iterations' in data.files:
                target_iterations = int(data['target_iterations'])
            phase = 'production'
            if 'phase' in data.files:
                phase = str(np.asarray(data['phase']).item())
            burn_completed_iterations = 0
            if 'burn_completed_iterations' in data.files:
                burn_completed_iterations = int(data['burn_completed_iterations'])
            burn_target_iterations = None
            if 'burn_target_iterations' in data.files:
                burn_target_iterations = int(data['burn_target_iterations'])

            return {
                'chain': chain,
                'lnprob': lnprob,
                'last_pos': last_pos,
                'completed_iterations': completed_iterations,
                'target_iterations': target_iterations,
                'phase': phase,
                'burn_completed_iterations': burn_completed_iterations,
                'burn_target_iterations': burn_target_iterations,
            }

    def draw_positions(self, params, models, initial_positions=None):
        """
        Draw the initial positions from the priors.

        PTSampler requires that the start positions be
        valid (i.e., log posterior is finite). To meet
        this, any invalid position is overwritten with
        the best position for that temperature.

        Parameters
        ----------
        params : Parameters
            The MCMC parameters.

        models : MCMCModel
            The MCMC models.

        Returns
        -------
        np.ndarray of float with shape [ntemps, nwalkers, ndim]
            The starting positions.
        """
        supplied = initial_positions is not None
        if supplied:
            pos = np.asarray(initial_positions, dtype=float).copy()
            expected = (self.ntemps, self.nwalkers, self.ndim)
            if pos.shape != expected:
                raise ValueError(f'Initial-position shape {pos.shape} does not match {expected}.')
            if not np.isfinite(pos).all():
                raise ValueError('Initial positions must all be finite.')
        else:
            pos = np.zeros((self.ntemps, self.nwalkers, self.ndim))
            for i in range(self.ntemps):
                for j, p in enumerate(params.fitting):
                    pos[i, :, j] = p.prior.draw(self.nwalkers)

        # Overwrite invalid positions (inf or NaN log-posterior) with each
        # temperature's best position. If no valid positions exist for a
        # temperature, resample up to max_tries before failing.
        log_p = np.full((self.ntemps, self.nwalkers), -np.inf)

        for i in range(self.ntemps):
            # evaluate log-posterior for each walker, treating NaN as -inf
            for j in range(self.nwalkers):
                lp = log_posterior_fn(pos[i, j], params, models)  # type: ignore
                if np.isnan(lp):
                    lp = -np.inf
                log_p[i, j] = lp

            valid = np.isfinite(log_p[i])
            print(f'Temperature {i}: {valid.sum()} valid walkers out of {self.nwalkers}')
            if supplied and not valid.all():
                raise ValueError(
                    f'Posterior-informed initial cloud has {(~valid).sum()} invalid walker(s) '
                    f'at temperature {i}.'
                )
            if valid.any():
            # replace invalid walkers with the best walker for this temp
                best = np.nanargmax(log_p[i])
                if not valid.all():
                    pos[i][~valid] = np.array(pos[i][best], copy=True)
            else:
            # no valid walkers: try to resample positions until at least one is valid
                max_tries = 1000
                for attempt in range(max_tries):
                    # resample all walkers from priors
                    for k, p in enumerate(params.fitting):
                        pos[i, :, k] = p.prior.draw(self.nwalkers)
                    for j in range(self.nwalkers):
                        lp = log_posterior_fn(pos[i, j], params, models)  # type: ignore
                        if np.isnan(lp):
                            lp = -np.inf
                        log_p[i, j] = lp
                    valid = np.isfinite(log_p[i])
                    if valid.any():
                        best = np.nanargmax(log_p[i])
                        pos[i][~valid] = np.array(pos[i][best], copy=True)
                        break
                else:
                    raise RuntimeError(
                        f'Failed to initialize any valid walker for temperature {i}'
                    )
            # replace any remaining invalids with the best
            best = np.nanargmax(log_p[i])
            pos[i][~np.isfinite(log_p[i])] = np.array(pos[i][best], copy=True)

        return pos

    def get_autocorr_time(self):
        """ Returns the autocorrelation time for the 0th temperature. """
        if self._legacy_chain_api:
            return self.chain.get_acts()[0]
        return self.sampler.get_autocorr_time()[0]

    def get_last_sample(self):
        """ Returns last samples with shape [ntemps, nwalkers, ndim]. """
        if self._legacy_chain_api:
            if self.chain is None:
                raise AttributeError(
                    'Tried to get the last sample, but there are no '
                    'samples. Have you called `run_mcmc` yet?'
                )
            return self.chain.x[-1]

        if self.sampler.chain is None:
            raise AttributeError(
                'Tried to get the last sample, but there are no '
                'samples. Have you called `run_mcmc` yet?'
            )
        return self.sampler.chain[:, :, -1, :]

    def get_value(self, name, flat=False, thin=1, discard=0, temp=0):
        """
        Get the attribute ``name``.

        Parameters
        ----------
        name : str
            Name of the attribute to retrieve.

        flat : bool, optional, default=False
            Flatten the chain across the ensemble.

        thin : int, optional, default=1
            Take only every ``thin`` steps from the
            chain.

        discard : int, optional, default=0
            Discard the first ``discard`` steps in the
            chain as burn-in.

        temp : int, optional, default=0
            Take only the ``temp`` attribute. Defaults to
            the temp at index ``0`` which is the highest
            probability temperature.

        Returns
        -------
        np.ndarray
        """
        if temp == 0:
            override = (
                self._temp0_chain_override
                if name == 'x'
                else self._temp0_logprob_override
                if name == 'logP'
                else None
            )
            if override is not None:
                v = override[discard + thin - 1::thin]
                if flat:
                    s = list(v.shape[1:])
                    s[0] = np.prod(v.shape[:2])
                    return v.reshape(s)
                return v

        if self._legacy_chain_api:
            if self.chain is None:
                raise AttributeError(
                    f'Tried to get {name}, but there '
                    f'are no chains. Have you called '
                    f'`run_mcmc` yet?'
                )

            try:
                v = getattr(self, name)
            except AttributeError:
                v = getattr(self.chain, name)
        else:
            # Map legacy names onto newer ptemcee properties.
            attr = {'x': 'chain', 'logP': 'logprobability'}.get(name, name)
            v = getattr(self.sampler, attr, None)
            if v is None:
                raise AttributeError(
                    f'Tried to get {name}, but there '
                    f'are no chains. Have you called '
                    f'`run_mcmc` yet?'
                )

            # New ptemcee stores shape as (ntemps, nwalkers, nsteps, ...).
            if len(v.shape) == 4:
                v = np.transpose(v, (2, 0, 1, 3))
            else:
                v = np.transpose(v, (2, 0, 1))

        if len(v.shape) == 4:
            # shape(iterations, ntemps, nwalkers, ndim)
            v = v[:, temp, :, :]
        else:
            # shape(iterations, ntemps, nwalkers)
            v = v[:, temp, :]

        # Discard and thin
        v = v[discard + thin - 1: self.iteration: thin]

        if flat:
            s = list(v.shape[1:])
            s[0] = np.prod(v.shape[:2])
            return v.reshape(s)
        return v

    def get_chain(self, **kwargs):
        """
        Get the stored chain of MCMC samples.

        Parameters
        ----------
        kwargs
            flat : bool, optional, default=False
                Flatten the chain across the ensemble.

            thin : int, optional, default=1
                Take only every ``thin`` steps from the
                chain.

            discard : int, optional, default=0
                Discard the first ``discard`` steps in the
                chain as burn-in.

            temp : int, optional, default=0
                Take only the ``temp`` chain. Defaults to
                the temp at the ``0``th index which corresponds
                to the highest probability temperature.

        Returns
        -------
        np.ndarray with shape [..., nwalkers, ndim]
            The samples contained in ``ptemcee.Chain.x``.
        """
        return self.get_value('x', **kwargs)

    def get_log_prob(self, **kwargs):
        """
        Get the chain of log probabilities evaluated at
        the MCMC samples.

        Parameters
        ----------
        kwargs
            flat : bool, optional, default=False
                Flatten the chain across the ensemble.

            thin : int, optional, default=1
                Take only every ``thin`` steps from the
                chain.

            discard : int, optional, default=0
                Discard the first ``discard`` steps in the
                chain as burn-in.

            temp : int, optional, default=0
                Take only the ``temp`` log prob. Defaults to
                the temp at the ``0``th index which corresponds
                to the highest probability temperature.

        Returns
        -------
        np.ndarray with shape [..., nwalkers]
            The chain of log probabilities.
        """
        return self.get_value("logP", **kwargs)


class EnsembleSampler(emcee.EnsembleSampler):
    """
    Adapter for ``emcee.EnsembleSampler``.
    """
    name = 'ensemble'

    def __init__(self, nwalkers, ndim, log_prob_fn, args, **kw):
        super().__init__(nwalkers, ndim, log_prob_fn, args=args, **kw)

    def draw_positions(self, params, initial_positions=None, **kwargs) -> np.ndarray:
        """
        Draw the initial positions from the priors.

        Parameters
        ----------
        params : Parameters
            The MCMC parameters.

        kwargs :
            For compatability with ``PTSampler.draw_positions``.

        Returns
        -------
        np.ndarray of float with shape [nwalkers, ndim]
            The starting positions.
        """
        if initial_positions is not None:
            pos = np.asarray(initial_positions, dtype=float).copy()
            expected = (self.nwalkers, self.ndim)
            if pos.shape != expected or not np.isfinite(pos).all():
                raise ValueError(f'Initial positions must be finite with shape {expected}.')
            return pos

        pos = np.zeros((self.nwalkers, self.ndim))

        for i, p in enumerate(params.fitting):
            pos[:, i] = p.prior.draw(self.nwalkers)

        return pos


class MCMC:
    """
    Performs MCMC sampling.

    Parameters
    ----------
    model : MCMCModels
        The model wrapper.

    parameters : Parameters
        The model parameters.
    """
    def __init__(self, model, parameters):
        # Model
        self.models = model
        self.params = parameters
        self.observation = model.obs

        # Sampler
        self.sampler = None
        self.burn_chain = None

        self.start_burn_pos = None
        self.start_run_pos = None

    @property
    def ndim(self):
        """ The number of fitting dimensions. """
        return len(self.params.fitting)

    def get_best_params(self, as_dict=True, **kwargs):
        """
        Returns the sampled values from the chain with the
        highest likelihood.

        Parameters
        ----------
        as_dict : bool, optional, default=True
            Should the samples be returned as a dict? Where
            key = param name and value = param value.

        kwargs : dict
            Any kwargs accepted by ``Parameters.samples_to_dict``.

        Returns
        -------
        dict or np.ndarray
            The values from the highest likelihood chain.
        """
        params = utils.get_best_samples(self.sampler)

        if as_dict:
            return self.params.samples_to_dict(params, **kwargs)
        return params

    def set_sampler(self, sampler, nwalkers, pool, ntemps=None, **kwargs):
        """
        Sets the sampler. Duh.

        Parameters
        ----------
        sampler : str
            The sampler name. Must be ``ensemble`` or ``parallel_tempered``.

        nwalkers : int
            The number of walkers.

        pool : ``ProcessPoolExecutor`` or ``ThreadPoolExecutor`` or ``nullcontext``
            The pool to use for multithreading/processing.
            See ``get_pool_context()`` for details.

        ntemps : int, optional
            The number of temperatures for ``parallel_tempered``.

        kwargs
            Any kwargs accepted by the sampler.
        """
        if sampler == 'ensemble':
            self.sampler = EnsembleSampler(
                nwalkers, self.ndim, log_posterior_fn,
                args=(self.params, self.models), pool=pool, **kwargs # type: ignore
            )

        elif sampler == 'parallel_tempered':
            self.sampler = PTSampler(
                ntemps, nwalkers, self.ndim, log_likelihood_fn, log_prior_fn,
                log_l_args=(self.params, self.models), log_p_args=(self.params,),
                pool=pool, **kwargs
            )

    def start_positions(self, resume=False, initial_positions=None):
        """
        Determines the starting positions.

        Parameters
        ----------
        resume : bool, optional, default=False
            Use the end of a previous run to determine
            the starting positions?

        Returns
        -------
        np.ndarray or ``emcee.State``
            The starting positions.
        """
        if resume and isinstance(self.sampler, EnsembleSampler):
            # Use the backend to determine start positions
            return self.sampler.get_last_sample()

        # Use priors to determine start positions
        return self.sampler.draw_positions(
            params=self.params, models=self.models, initial_positions=initial_positions
        )

    def run(
        self, nwalkers, iterations, burn=0, sampler='ensemble',
        workers=None, ntemps=None, sampler_kw=None, run_kw=None,
        resume=False, checkpoint_path=None, checkpoint_interval=0,
        initial_positions=None
    ):
        """
        Runs the MCMC sampling routine.

        Parameters
        ----------
        nwalkers : int
            The number of walkers.

        iterations : int
            The number of iterations.

        burn : int, optional, default=0
            The number of iterations to burn. If ``burn>0``,
            stores the burn sampler to ``self.burn_sampler``
            before resetting it for the main run.

        sampler : str, optional, default='ensemble'
            Must be ``ensemble`` or ``parallel_tempered``.

        workers : int, optional, default=None
            The max number of workers to use.

        ntemps : int, optional, default=None
            The number of temperatures for ``PTSampler``.

        sampler_kw : dict, optional
            Any kwargs accepted by the sampler.

        run_kw : dict, optional
            Any kwargs accepted by ``run_mcmc``.

        resume : bool, optional, default=False
            Resume from a previous run?

        checkpoint_path : str or Path, optional, default=None
            Resume-state path for ``parallel_tempered`` runs.

        checkpoint_interval : int, optional, default=0
            Save resume-state every N production iterations for
            ``parallel_tempered``. Set ``0`` to disable periodic saves.
        """
        run_options = dict(run_kw or {})

        executor = os.environ.get('JETFIT_POOL_EXECUTOR', 'process').strip().lower()
        if executor not in ('process', 'thread'):
            executor = 'process'

        with get_pool_context(workers, executor=executor) as pool:
            self.set_sampler(
                sampler, nwalkers, pool, ntemps, **(sampler_kw or {})
            )

            is_pt = isinstance(self.sampler, PTSampler)
            checkpoint = (
                Path(checkpoint_path)
                if (is_pt and checkpoint_path is not None)
                else None
            )

            checkpoint_interval = int(checkpoint_interval or 0)
            if checkpoint_interval < 0:
                raise ValueError('checkpoint_interval must be >= 0.')

            resumed_chain = None
            resumed_log_prob = None
            completed_iterations = 0
            resumed_from_checkpoint = False
            target_iterations = int(iterations)
            burn_target_iterations = int(burn)
            burn_completed_offset = 0

            if is_pt and resume:
                if checkpoint is None:
                    raise ValueError(
                        'Resume for parallel_tempered requires a checkpoint_path.'
                    )
                if not checkpoint.exists():
                    raise FileNotFoundError(
                        f'Cannot resume parallel_tempered run; checkpoint not found: '
                        f'{checkpoint}'
                    )

                state = self.sampler.load_resume_state(checkpoint)
                phase = state.get('phase', 'production')
                if phase == 'burn':
                    self.start_burn_pos = state['last_pos']
                    burn_completed_offset = int(
                        state.get('burn_completed_iterations', 0)
                    )
                    burn = max(0, burn_target_iterations - burn_completed_offset)
                    resumed_from_checkpoint = False
                elif phase == 'production':
                    self.start_run_pos = state['last_pos']
                    resumed_chain = state['chain']
                    resumed_log_prob = state['lnprob']
                    completed_iterations = int(state['completed_iterations'])
                    resumed_from_checkpoint = True
                    burn = 0
                else:
                    raise ValueError(
                        f'Unsupported checkpoint phase {phase!r} in {checkpoint}'
                    )

            if not resumed_from_checkpoint:
                start_pos = (
                    self.start_burn_pos
                    if is_pt and resume and hasattr(self, 'start_burn_pos')
                    else self.start_positions(resume, initial_positions)
                )

                if burn < 1:
                    self.start_run_pos = start_pos

                else:
                    self.start_burn_pos = start_pos

                    if is_pt and checkpoint is not None and checkpoint_interval > 0:
                        current_pos = self.start_burn_pos
                        produced_burn = 0
                        while produced_burn < int(burn):
                            step = min(
                                checkpoint_interval,
                                int(burn) - produced_burn,
                            )
                            current_pos = self.sampler.run_mcmc(
                                current_pos, step, **run_options
                            )
                            produced_burn = int(self.sampler.iteration)
                            self.sampler.save_resume_state(
                                checkpoint,
                                completed_iterations=0,
                                target_iterations=target_iterations,
                                phase='burn',
                                burn_completed_iterations=(
                                    burn_completed_offset + produced_burn
                                ),
                                burn_target_iterations=burn_target_iterations,
                            )
                        self.start_run_pos = current_pos
                    else:
                        # Run burn in and save the last position
                        self.start_run_pos = (
                            self.sampler.run_mcmc(
                                self.start_burn_pos, burn, **run_options
                            )
                        )

                    # Save the chain if desired for diagnostics. Cannot
                    # save the entire sampler because deepcopy detaches
                    # the pool which prevents multiprocessing/threading
                    self.burn_chain = copy.deepcopy(self.sampler.get_chain())
                    self.sampler.reset()

                    # End-of-burn NaN-cell gate (~2s): catch ODE stiffness
                    # failures on cold walkers before spending days in production.
                    self._check_burn_nan_gate(self.start_run_pos)

            remaining_iterations = target_iterations - completed_iterations
            if remaining_iterations < 0:
                raise ValueError(
                    f'Resume checkpoint has {completed_iterations} iterations, '
                    f'but current run_length is only {target_iterations}.'
                )

            if remaining_iterations == 0:
                if (
                    is_pt
                    and resumed_chain is not None
                    and resumed_log_prob is not None
                ):
                    self.sampler.set_temp0_overrides(resumed_chain, resumed_log_prob)
                return

            if is_pt and checkpoint is not None and checkpoint_interval > 0:
                current_pos = self.start_run_pos
                produced_iterations = 0

                while produced_iterations < remaining_iterations:
                    step = min(
                        checkpoint_interval,
                        remaining_iterations - produced_iterations
                    )
                    current_pos = self.sampler.run_mcmc(
                        current_pos, step, **run_options
                    )
                    produced_iterations = int(self.sampler.iteration)

                    if (
                        resumed_chain is not None
                        and resumed_log_prob is not None
                    ):
                        combined_chain = np.concatenate(
                            (resumed_chain, self.sampler.get_chain()),
                            axis=0,
                        )
                        combined_log_prob = np.concatenate(
                            (resumed_log_prob, self.sampler.get_log_prob()),
                            axis=0,
                        )
                    else:
                        combined_chain = None
                        combined_log_prob = None

                    self.sampler.save_resume_state(
                        checkpoint,
                        completed_iterations=completed_iterations + produced_iterations,
                        target_iterations=target_iterations,
                        chain=combined_chain,
                        lnprob=combined_log_prob,
                    )
            else:
                # Run production
                self.sampler.run_mcmc(
                    self.start_run_pos, remaining_iterations, **run_options
                )

            if is_pt and resumed_chain is not None and resumed_log_prob is not None:
                combined_chain = np.concatenate(
                    (resumed_chain, self.sampler.get_chain()),
                    axis=0,
                )
                combined_log_prob = np.concatenate(
                    (resumed_log_prob, self.sampler.get_log_prob()),
                    axis=0,
                )
                self.sampler.set_temp0_overrides(combined_chain, combined_log_prob)

            if is_pt and checkpoint is not None:
                self.sampler.save_resume_state(
                    checkpoint,
                    completed_iterations=int(self.sampler.get_chain().shape[0]),
                    target_iterations=target_iterations,
                )

    def _check_burn_nan_gate(self, positions, n_sample=10):
        """Inspect up to ``n_sample`` cold walkers at the end of burn-in for
        VegasAfterglow ODE NaN cells (which observer.h would silently zero out).

        If any sampled cold walker has NaN shock cells while ``vegas_rtol`` is
        looser than ``1e-8``, automatically tighten ``self.models.afg_kw['vegas_rtol']``
        to ``1e-8`` before production begins instead of cancelling the run.
        """
        if os.environ.get('JETFIT_SKIP_BURN_NAN_GATE', '0').strip().lower() in (
            '1', 'true', 'yes', 'on'
        ):
            return
        pos = np.asarray(positions, dtype=float)
        if pos.ndim == 3:
            cold = pos[0]
        elif pos.ndim == 2:
            cold = pos
        else:
            return
        if cold.shape[0] == 0:
            return

        t_all = np.asarray(self.models.obs.as_arrays.times, dtype=float)
        if t_all.size == 0:
            return
        t_min_s = float(np.min(t_all)) * 86400.0
        t_max_s = float(np.max(t_all)) * 86400.0

        pick = np.linspace(0, cold.shape[0] - 1, min(int(n_sample), cold.shape[0]), dtype=int)

        def _scan_walkers(override_rtol=None):
            bad_list = []
            for wi in pick:
                p_dict = self.params.samples_to_dict(cold[wi])
                model_kw = dict(p_dict.get('model') or {})
                afg_kw = dict(self.models.afg_kw)
                if override_rtol is not None:
                    model_kw.pop('vegas_rtol', None)
                    afg_kw['vegas_rtol'] = float(override_rtol)
                elif 'vegas_rtol' in model_kw and 'vegas_rtol' in afg_kw:
                    afg_kw.pop('vegas_rtol', None)
                try:
                    afg = self.models.afg_model(**model_kw, **afg_kw)
                except Exception:
                    continue
                vm = getattr(afg, 'vegas_model', None)
                if vm is None or not hasattr(vm, 'details'):
                    return None  # non-VegasAfterglow model
                try:
                    det = vm.details(t_min_s, t_max_s)
                    G = np.asarray(det.fwd.Gamma)
                    bad_rays = int(np.sum(np.any(~np.isfinite(G), axis=-1)))
                    tot_rays = int(G.size // G.shape[-1]) if G.shape[-1] > 0 else 0
                    if bad_rays > 0:
                        bad_list.append((
                            int(wi),
                            bad_rays,
                            tot_rays,
                            p_dict.get('model', {}).get('omega'),
                            getattr(afg, 'vegas_rtol', None),
                        ))
                except Exception:
                    continue
            return bad_list

        bad_walkers = _scan_walkers()
        if not bad_walkers:
            return

        frac_bad = len(bad_walkers) / float(len(pick))
        if frac_bad <= 0.5:
            return

        current_rtol = bad_walkers[0][4]
        sample_str = ', '.join(
            f"walker {wi}: {b}/{tot} NaN rays (omega={om}, rtol={rt})"
            for wi, b, tot, om, rt in bad_walkers[:5]
        )
        if current_rtol is None or float(current_rtol) > 1e-8:
            fixed_rtol = [
                p for p in self.params.all
                if p.category == 'model' and p.name == 'vegas_rtol' and p.fixed
            ]
            if fixed_rtol:
                for p in fixed_rtol:
                    p.value = 1e-8
                self.models.afg_kw.pop('vegas_rtol', None)
            else:
                self.models.afg_kw['vegas_rtol'] = 1e-8
            recheck = _scan_walkers(override_rtol=1e-8) or []
            print(
                f"[burn_nan_gate] Detected NaN shock cells in {len(bad_walkers)}/{len(pick)} "
                f"({100.0 * frac_bad:.0f}% > 50%) end-of-burn cold walkers at rtol={current_rtol} "
                f"[{sample_str}]. Tightened vegas_rtol -> 1e-8 for production "
                f"(recheck at 1e-8: {len(recheck)}/{len(pick)} walkers with NaN).",
                flush=True,
            )
        else:
            print(
                f"[burn_nan_gate] WARNING: {len(bad_walkers)}/{len(pick)} end-of-burn "
                f"cold walkers still have NaN shock cells at rtol={current_rtol} [{sample_str}].",
                flush=True,
            )


class MCMCModels:
    """
    Container for MCMC models used during fitting.

    Parameters
    ----------
    obs : Observation
        The observational data.

    afg_model :
        The afterglow model.

    afg_kw : dict, optional
        Any kwargs needed to instantiate the model.

    ext_model : optional
        The dust extinction model.

    ext_mw_pc : np.ndarray, optional
        The pre-computed Milky Way extinction values.

    ext_sf_pc : np.ndarray, optional
        The pre-computed source-frame extinction values.
    """
    def __init__(
        self, obs, afg_model,
        afg_kw=None, ext_model=None, ext_mw_pc=None, ext_sf_pc=None,
        bandpass_integration=None, bandpass_nodes=None,
        bandpass_selective=None, bandpass_x_threshold=None,
        source_extinction_model=None,
        igm_absorption_model=None, host_hi_absorption_model=None,
        generic_filter_policy=None, filter_overrides=None,
        host_flux_convention=None,
    ):
        # Afterglow
        self.afg_model = afg_model
        self.afg_kw = afg_kw if afg_kw else {}

        # Extinction
        self.ext_model = ext_model
        self.ext_mw_pc = ext_mw_pc
        self.ext_sf_pc = ext_sf_pc
        self.source_extinction_model = normalize_source_extinction_model(
            source_extinction_model
        )
        self.igm_absorption_model = normalize_igm_absorption_model(
            igm_absorption_model
        )
        self.host_hi_absorption_model = normalize_host_hi_absorption_model(
            host_hi_absorption_model
        )

        # Observation
        self.obs = obs
        setting = (
            os.environ.get('JETFIT_BANDPASS_INTEGRATION', '')
            if bandpass_integration is None else str(bandpass_integration)
        ).strip().lower()
        self.bandpass_enabled = setting in (
            '1', 'true', 'yes', 'on', 'verified', 'swift_uvot'
        )
        self.bandpass_mode = 'verified' if self.bandpass_enabled else 'none'
        configured_nodes = int(
            os.environ.get('JETFIT_BANDPASS_NODES', '16')
            if bandpass_nodes is None else bandpass_nodes
        )
        if self.bandpass_enabled and configured_nodes == 1:
            raise ValueError('Bandpass nodes must be 0 (full curve) or at least 2.')
        self.bandpass_nodes = None if configured_nodes <= 0 else configured_nodes

        # Integrate every verified response by default. The 3.3 um^-1
        # selective shortcut remains opt-in for measured error-budget tests.
        selective_setting = (
            os.environ.get('JETFIT_BANDPASS_SELECTIVE', '0')
            if bandpass_selective is None else str(bandpass_selective)
        ).strip().lower()
        self.bandpass_selective = selective_setting in (
            '1', 'true', 'yes', 'on'
        )
        self.bandpass_x_threshold = float(
            os.environ.get(
                'JETFIT_BANDPASS_X_THRESHOLD',
                str(X_INTEGRATION_THRESHOLD_INV_MICRON),
            )
            if bandpass_x_threshold is None else bandpass_x_threshold
        )

        # Attenuation-quadrature refinement (2026-09-25 verification audit).
        # The tabulated response grid (10 A for UVOT) cannot resolve a STEP in
        # transmission that falls inside one cell (Inoue Lyman-series red
        # edges, the source Lyman limit, dust-law domain edges) nor the steep
        # host damping wing; measured against a dense independent reference
        # this cost well above the 0.1%
        # target (full study, 2026-09-25: up to 16% for bands with T >= 1e-2
        # and 64% overall without refinement; reports/2026_09_25_filter_
        # integration_verification/convergence). Cells containing a known
        # step, or whose transmission changes
        # by more than ``bandpass_refine_tolerance`` in ln T across the cell,
        # are split into ``bandpass_refine_subdivisions`` sub-cells with their
        # photon weight conserved. If no cell qualifies the result is
        # bit-identical to the unrefined rule. JETFIT_BANDPASS_REFINE=0 turns it
        # off to reproduce earlier runs exactly.
        self.bandpass_refine = os.environ.get(
            'JETFIT_BANDPASS_REFINE', '1'
        ).strip().lower() in ('1', 'true', 'yes', 'on')
        self.bandpass_refine_tolerance = 0.1
        # Evaluate all bands' quadrature samples in one afterglow call
        # (JETFIT_BANDPASS_BATCH=0 restores one call per band).
        self.bandpass_batch = os.environ.get(
            'JETFIT_BANDPASS_BATCH', '0'
        ).strip().lower() in ('1', 'true', 'yes', 'on')
        # Use the engine's outer-product evaluator (t x nu) for band samples
        # when the afterglow model provides one (JETFIT_BANDPASS_ENGINE_GRID=0
        # falls back to paired (t, nu) requests; results are identical).
        self.bandpass_engine_grid = os.environ.get(
            'JETFIT_BANDPASS_ENGINE_GRID', '1'
        ).strip().lower() not in ('0', 'false', 'no', 'off')
        # Shared 1-grid IR-to-UV constant log-spacing (default 0.20 dex) across
        # all non-dark integrated bands and unintegrated IR/optical bands.
        self.bandpass_shared_grid = os.environ.get(
            'JETFIT_BANDPASS_SHARED_GRID', '1'
        ).strip().lower() not in ('0', 'false', 'no', 'off')
        self.bandpass_shared_dex = float(
            os.environ.get('JETFIT_BANDPASS_SHARED_DEX', '0.20')
        )
        self.bandpass_refine_subdivisions = int(
            os.environ.get('JETFIT_BANDPASS_REFINE_SUBDIVISIONS', '8')
        )

        # Interpolation of the intrinsic spectrum between compressed nodes
        # (2026-09-25 verification audit). Both are in (ln lambda, ln F_nu).
        # Measured on the real UVOT/HST curves at 16 nodes against a dense
        # independent reference (2026-09-25): 'linear' (the earlier
        # behaviour) reaches 0.24% for a smooth self-absorption turnover;
        # 'cubic' (not-a-knot spline) stays below 9e-5 for every smooth
        # Granot & Sari (2002) shape tested, with no extra model evaluations.
        # Neither resolves a HARD KINK between nodes (undeclared kinked
        # spectra reach ~0.76% with cubic, sometimes worse than linear), so
        # models declaring ``sharp = True`` are evaluated at every tabulated
        # wavelength instead (see integrate_spectral_bandpass). Nothing
        # detects kinks automatically: a model whose spectrum has hard breaks
        # MUST declare ``sharp = True``.
        # JETFIT_BANDPASS_INTERPOLATION=linear reproduces earlier runs.
        self.bandpass_interpolation = os.environ.get(
            'JETFIT_BANDPASS_INTERPOLATION', 'cubic'
        ).strip().lower()
        if self.bandpass_interpolation not in ('cubic', 'linear'):
            raise ValueError(
                "JETFIT_BANDPASS_INTERPOLATION must be 'cubic' or 'linear', "
                f"not {self.bandpass_interpolation!r}."
            )

        # Where the compressed intrinsic-spectrum nodes go (2026-09-25 audit).
        # 'transmitted': quantiles of response weight x attenuation, i.e. where
        # the detected photons come from. 'response': quantiles of the response
        # alone (earlier behaviour). They differ only when attenuation reshapes
        # the band; e.g. UVW2 at z~3.5 behind a host absorber, whose Lyman-limit
        # cut removes the whole main band so that the surviving photons are
        # its red wing: with 'response' nodes the spectrum there is
        # interpolated across one long gap (measured 2.9% error), with
        # 'transmitted' nodes it is sampled where it matters. No extra model
        # evaluations. JETFIT_BANDPASS_NODE_PLACEMENT=response reproduces
        # earlier runs.
        self.bandpass_node_placement = os.environ.get(
            'JETFIT_BANDPASS_NODE_PLACEMENT', 'transmitted'
        ).strip().lower()
        if self.bandpass_node_placement not in ('transmitted', 'response'):
            raise ValueError(
                "JETFIT_BANDPASS_NODE_PLACEMENT must be 'transmitted' or "
                f"'response', not {self.bandpass_node_placement!r}."
            )

        # A response whose detector convention is unknown cannot be
        # integrated without inventing a measure; fail now with the reason
        # rather than turning every likelihood call into NaN later.
        # Which response each spectral label uses (2026-12-23). Generic labels
        # follow an explicit, recorded policy (jetfit.core.bandpass); the
        # catalogue frequency guards against a label naming a different band.
        self.generic_filter_policy = normalize_generic_filter_policy(
            os.environ.get('JETFIT_GENERIC_FILTER_POLICY', '')
            if generic_filter_policy is None else generic_filter_policy
        )
        self.filter_overrides = dict(filter_overrides or {})
        requested_host = str(
            os.environ.get('JETFIT_HOST_FLUX_CONVENTION', '')
            if host_flux_convention is None else host_flux_convention
        ).strip().lower()
        if requested_host not in ('', 'intrinsic', 'observed'):
            raise ValueError("host_flux_convention must be 'intrinsic', 'observed' or unset")
        # Unset -> the documented historical definition (see model_extinction).
        self.host_flux_convention = requested_host or 'intrinsic'
        self.host_flux_convention_origin = (
            'config' if requested_host else 'default_historical')
        arrays = getattr(obs, 'as_arrays', None)
        bands_all = np.asarray(getattr(arrays, 'bands', np.array([], dtype=str)))
        spectral = np.asarray(
            getattr(arrays, 'sflux_loc', np.ones(bands_all.size, bool)), dtype=bool,
        )
        freqs_all = np.asarray(getattr(arrays, 'frequencies',
                                       np.full(bands_all.size, np.nan)), dtype=float)
        self.band_resolution = {}
        self._band_nominal_frequency = {}
        for band in np.unique(bands_all[spectral]):
            rows = spectral & (bands_all == band)
            values, counts = np.unique(freqs_all[rows], return_counts=True)
            nominal = float(values[np.argmax(counts)]) if values.size else None
            self._band_nominal_frequency[str(band)] = nominal
            self.band_resolution[str(band)] = resolve_response(
                str(band), nominal, self.generic_filter_policy, self.filter_overrides,
                getter=get_bandpass,
            )
        # A response whose convention is unknown cannot be integrated without
        # inventing a measure; fail now with the reason rather than turning
        # every likelihood call into NaN later.
        if self.bandpass_enabled:
            for band, (response, _info) in self.band_resolution.items():
                if response is not None and response.response_convention == 'unknown':
                    raise ValueError(
                        f'Band {band!r}: response convention unknown '
                        f'({response.convention_basis}); state it before '
                        'enabling bandpass integration.'
                    )

    def band_response(self, band):
        """The response assigned to a data label (``None``: monochromatic).

        Resolved on each call through this module's ``get_bandpass`` (cached
        loader), so the assignment always matches the current registry.
        """
        band = str(band)
        nominal = self._band_nominal_frequency.get(band)
        return resolve_response(band, nominal, self.generic_filter_policy,
                                self.filter_overrides, getter=get_bandpass)[0]

    def model(self, params):
        """
        Models the observed GRB afterglow flux.

        Parameters
        ----------
        params : dict
            The dict returned from `Parameters.samples_to_dict`.

        Returns
        -------
        np.ndarray of float
            The modeled observed GRB afterglow flux.
        """
        # Instantiate once so the same dynamics can also evaluate passband nodes.
        try:
            afterglow = self.afg_model(**params.get('model'), **self.afg_kw)
            use_fast_bp = (
                self.bandpass_enabled
                and self.bandpass_engine_grid
                and self.bandpass_shared_grid
                and self.bandpass_nodes is not None
                and not bool(getattr(afterglow, 'sharp', False))
                and hasattr(afterglow, 'spectral_flux_grid')
            )
            if use_fast_bp:
                modeled, bandpass_mask = self._model_fast_bandpasses(
                    afterglow, params
                )
            else:
                modeled = afterglow.model(self.obs)
                bandpass_mask = np.zeros(self.obs.length, dtype=bool)
                if self.bandpass_enabled:
                    modeled, bandpass_mask = self.model_bandpasses(
                        afterglow, modeled, params
                    )
        except Exception as e:
            if os.environ.get('JETFIT_DEBUG_MODEL_EXCEPTIONS', '0') == '1':
                print(e)
            return np.array([np.nan])

        if np.isnan(modeled.min()):
            return np.array([np.nan])

        # Correct for dust and host then return
        return self.model_extinction(modeled, params, skip_mask=bandpass_mask)

    def _model_fast_bandpasses(self, afterglow, params):
        """Fast 1-grid IR-to-UV bandpass + mono optical evaluation with global
        ``[t_min, t_max]`` pinning and dark-band short-circuiting.

        Evaluates all IR-to-UV spectral rows (``nu >= 1e13 Hz``: both
        integrated bandpass filters and unintegrated monochromatic IR/optical
        bands) from ONE shared constant-log-spacing ``spectral_flux_grid`` call
        (default ``0.20 dex``), then calls ``afterglow.model(obs, subset=...)``
        only for remaining rows (X-ray 4-GL + any sub-mm/radio rows).
        """
        arr = self.obs.as_arrays
        n_obs = self.obs.length
        t_all = np.asarray(arr.times, dtype=float)
        t_gmin = float(np.min(t_all))
        t_gmax = float(np.max(t_all))

        sflux_loc = np.asarray(arr.sflux_loc, dtype=bool)
        freqs_all = np.asarray(arr.frequencies, dtype=float)
        bands = np.asarray(arr.bands)
        z = float((params.get('model') or {}).get('z') or 0.0)

        # All IR-to-UV spectral rows (lambda <= 30 um -> nu >= 1e13 Hz)
        ir_uv_mask = sflux_loc & np.isfinite(freqs_all) & (freqs_all >= 1.0e13)
        integrated = np.zeros(n_obs, dtype=bool)
        bp_plans = []
        lam_lo_all = np.inf
        lam_hi_all = 0.0

        for band in np.unique(bands[ir_uv_mask]):
            bstr = str(band)
            rows = ir_uv_mask & (bands == band)
            indices = np.flatnonzero(rows)
            response = self.band_response(bstr)
            is_bp = (response is not None) and (
                (not self.bandpass_selective)
                or requires_bandpass_integration(
                    response, z, x_threshold=self.bandpass_x_threshold
                )
            )
            if is_bp:
                integrated[indices] = True
                wavelength, weights = response.quadrature(None)
                if self.bandpass_refine:
                    wavelength, weights = self._refined_attenuation_quadrature(
                        response, wavelength, weights, params, bstr
                    )
                attenuation = self._node_extinction(
                    1.0e4 / wavelength, params, band=bstr
                )
                tw = weights * attenuation
                if np.all(tw <= 0.0):
                    # Dark-band short-circuit: zero transmitted flux everywhere
                    bp_plans.append((indices, t_all[indices], None, None))
                    continue
                nz = np.flatnonzero(tw > 0.0)
                lam_lo = float(wavelength[nz[0]])
                lam_hi = float(wavelength[nz[-1]])
                if lam_lo < lam_lo_all:
                    lam_lo_all = lam_lo
                if lam_hi > lam_hi_all:
                    lam_hi_all = lam_hi
                bp_plans.append((indices, t_all[indices], wavelength[nz], tw[nz]))
            else:
                wl_mono = C_ANGSTROM_PER_SECOND / freqs_all[indices]
                lam_lo_all = min(lam_lo_all, float(np.min(wl_mono)))
                lam_hi_all = max(lam_hi_all, float(np.max(wl_mono)))

        mono_ir_uv = ir_uv_mask & (~integrated)
        covered_mask = integrated | mono_ir_uv

        # Evaluate only uncovered rows (X-ray + sub-mm/radio) via afterglow.model
        rem_mask = ~covered_mask
        if np.any(rem_mask):
            modeled = np.asarray(
                afterglow.model(self.obs, subset=rem_mask), dtype=float
            )
            if modeled.size != n_obs:
                return modeled, integrated
        else:
            if not getattr(afterglow, 'is_valid', True):
                return np.array([np.nan]), integrated
            modeled = np.zeros(n_obs, dtype=float)

        # Fill dark bands directly
        active_bp = []
        t_needed = []
        for indices, b_times, wl_nz, tw_nz in bp_plans:
            if wl_nz is None:
                modeled[indices] = 0.0
            else:
                active_bp.append((indices, b_times, wl_nz, tw_nz))
                t_needed.append(b_times)
        if np.any(mono_ir_uv):
            t_needed.append(t_all[mono_ir_uv])

        if t_needed and np.isfinite(lam_lo_all) and lam_hi_all >= lam_lo_all > 0.0:
            decades = math.log10(max(lam_hi_all / lam_lo_all, 1.0001))
            dex = max(float(self.bandpass_shared_dex), 0.02)
            K = max(4, int(math.ceil(decades / dex)) + 1)
            nu_lo = C_ANGSTROM_PER_SECOND / lam_hi_all
            nu_hi = C_ANGSTROM_PER_SECOND / lam_lo_all
            nu_grid = np.geomspace(nu_lo, nu_hi, K)

            t_u = np.unique(np.concatenate([np.array([t_gmin, t_gmax])] + t_needed))
            # WallVegasAMpy spectral_flux_grid returns (n_nu, n_t); transpose to (n_t, n_nu)
            F_grid = np.asarray(afterglow.spectral_flux_grid(t_u, nu_grid), dtype=float).T
            if np.any(~np.isfinite(F_grid)) or np.any(F_grid <= 0.0):
                raise ValueError('Bandpass model flux must be finite and positive.')
            log_nu_grid = np.log(nu_grid)
            log_F_grid = np.log(F_grid)

            # 1. Integrated bandpass filters (full-res attenuation already in tw_nz)
            for indices, b_times, wl_nz, tw_nz in active_bp:
                t_pos = np.searchsorted(t_u, b_times)
                u_pos, inv = np.unique(t_pos, return_inverse=True)
                log_nu_t = np.log(C_ANGSTROM_PER_SECOND / wl_nz)
                F_u = np.exp(
                    CubicSpline(log_nu_grid, log_F_grid[u_pos], axis=1)(log_nu_t)
                )
                modeled[indices] = (F_u @ tw_nz)[inv]

            # 2. Monochromatic IR/optical rows (intrinsic F_nu; extinction applied later)
            if np.any(mono_ir_uv):
                m_idx = np.flatnonzero(mono_ir_uv)
                t_pos = np.searchsorted(t_u, t_all[m_idx])
                u_pos, inv_t = np.unique(t_pos, return_inverse=True)
                u_log_nu, inv_f = np.unique(np.log(freqs_all[m_idx]), return_inverse=True)
                F_mat = np.exp(
                    CubicSpline(log_nu_grid, log_F_grid[u_pos], axis=1)(u_log_nu)
                )
                modeled[m_idx] = F_mat[inv_t, inv_f]

        return modeled, integrated

    def model_afterglow(self, params):
        """
        Models the unextinguished GRB afterglow flux.

        Parameters
        ----------
        params : dict
            The dict returned from `Parameters.samples_to_dict`.

        Returns
        -------
        np.ndarray of float
            The modeled GRB afterglow flux.
        """
        return self.afg_model(
            **params.get('model'), **self.afg_kw).model(self.obs)

    def model_bandpasses(self, afterglow, modeled, params):
        """Replace supported monochromatic rows with photon-weighted fluxes.

        Each replaced row is the band average of the ATTENUATED spectrum,
        F_nu(lambda) x dust(lambda) x H I(lambda) x Milky Way(lambda), formed
        through the response with the measure its convention implies (see
        :meth:`integrate_spectral_bandpass`). Unsupported or
        instrument-ambiguous labels retain the historical monochromatic model,
        as does a verified-response band whose whole response lies below the
        x = 3.3 um^-1 boundary at this burst's redshift when
        ``self.bandpass_selective`` is explicitly on (see
        :func:`jetfit.core.bandpass.requires_bandpass_integration`).
        """
        modeled = np.asarray(modeled, dtype=float).copy()
        integrated = np.zeros(self.obs.length, dtype=bool)
        spectral = self.obs.as_arrays.sflux_loc
        bands = self.obs.as_arrays.bands
        times = self.obs.as_arrays.times
        z = float((params.get('model') or {}).get('z') or 0.0)
        plans = []

        for band in np.unique(bands[spectral]):
            response = self.band_response(band)
            if response is None:
                continue
            if self.bandpass_selective and not requires_bandpass_integration(
                response, z, x_threshold=self.bandpass_x_threshold
            ):
                continue
            rows = spectral & (bands == band)
            indices = np.flatnonzero(rows)
            if not self.bandpass_batch:
                modeled[indices] = self.integrate_spectral_bandpass(
                    afterglow, str(band), times[indices], params
                )
            else:
                plans.append((indices, self._band_plan(
                    afterglow, str(band), times[indices], params)))
            integrated[indices] = True
        if plans:
            # One afterglow evaluation for every band's samples (ascending
            # time, as VegasAfterglow requires), then split back per band.
            eval_t = np.concatenate([plan['eval_times'] for _, plan in plans])
            eval_nu = np.concatenate([plan['eval_frequencies'] for _, plan in plans])
            order = np.lexsort((eval_nu, eval_t))
            sampled_sorted = np.asarray(
                afterglow.spectral_flux(eval_t[order], eval_nu[order]), dtype=float
            )
            sampled = np.empty_like(sampled_sorted)
            sampled[order] = sampled_sorted
            offset = 0
            for indices, plan in plans:
                n = plan['eval_times'].size
                modeled[indices] = self._finish_band(plan, sampled[offset:offset + n])
                offset += n
        return modeled, integrated

    def bandpass_treatment(self, z):
        """Report, per spectral band, how :meth:`model_bandpasses` treats it.

        Read-only provenance for run metadata; it does not change the
        likelihood. Mirrors the decision sequence of ``model_bandpasses``
        (a test asserts the two agree) and adds the *reason* and the kind of
        response (``instrument`` / ``canonical_system`` / ``monochromatic``,
        see :func:`jetfit.core.bandpass.response_source`).
        """
        spectral = np.asarray(self.obs.as_arrays.sflux_loc, dtype=bool)
        bands = np.asarray(self.obs.as_arrays.bands)
        report = {}
        for band in np.unique(bands[spectral]):
            band = str(band)
            response, info = resolve_response(
                band, self._band_nominal_frequency.get(band), self.generic_filter_policy,
                self.filter_overrides, getter=get_bandpass)
            kind = info.get('kind', 'monochromatic')
            entry = {
                'response_source': {'instrument': 'instrument', 'override': 'override',
                                    'canonical_approximation': 'canonical_system'}.get(
                                        kind, 'monochromatic'),
                'response_assignment': kind,
                'response_name': info.get('response'),
                'response_file': info.get('file_relative') or info.get('file'),
                'response_file_sha256': info.get('file_sha256'),
                'response_convention': info.get('response_convention'),
                'generic_filter_policy': self.generic_filter_policy,
            }
            if info.get('problem'):
                entry['assignment_problem'] = info['problem']
            if not self.bandpass_enabled:
                entry.update(treatment='monochromatic',
                             reason='bandpass integration disabled')
            elif response is None:
                entry.update(treatment='monochromatic', reason=info.get('reason', ''))
            elif self.bandpass_selective and not requires_bandpass_integration(
                response, float(z or 0.0),
                x_threshold=self.bandpass_x_threshold,
            ):
                entry.update(
                    treatment='monochromatic',
                    reason='selective mode: response entirely below '
                           f'x={self.bandpass_x_threshold:g} um^-1 at z={float(z or 0.0):g}',
                )
            else:
                entry.update(treatment='integrated', reason=info.get('reason', 'verified response'))
            report[band] = entry
        return report

    def integrate_spectral_bandpass(self, afterglow, band, times, params):
        """Evaluate one spectral band at arbitrary observer times.

        The intrinsic spectrum may use compressed response nodes, but the
        attenuation and final quadrature always use the complete archived
        response curve (refined around attenuation steps, see __init__). This
        is the shared implementation for the likelihood and post-fit
        light-curve products.

        Pipeline (2026-10 team decision; all observer frame, lambda in A):

            intrinsic F_nu(lambda)
              x source-frame dust  T_src(x = (1+z)/lambda[um])
              x hydrogen (IGM, host)  T_HI(lambda)
              x Milky Way dust  T_MW(x = 1/lambda[um])
              = attenuated spectrum, evaluated at every quadrature node
              -> response-weighted sum:
            <F_nu> = sum_i F_nu(c/lambda_i) T_src T_HI T_MW (lambda_i) * w_i,

        i.e. attenuation is a function of wavelength applied BEFORE the
        filter integral; no attenuation is ever applied as one scalar to the
        band-integrated flux, so partial-band absorption is resolved by the
        response itself. The weights w_i are the response's own measure
        (``Bandpass.quadrature``): R dlambda/lambda for a photon-counting
        response, T dlambda/lambda^2 for an energy-counting one, normalized
        -- so <F_nu> is the AB-equivalent mean the detector would report.
        """
        plan = self._band_plan(afterglow, band, times, params)
        grid = getattr(afterglow, 'spectral_flux_grid', None)
        if grid is not None and self.bandpass_engine_grid:
            # WallVegasAMpy spectral_flux_grid returns (n_nu, n_t); transpose to (n_t, n_nu)
            sampled = np.asarray(grid(
                plan['times'], C_ANGSTROM_PER_SECOND / plan['sample_wavelength']
            ), dtype=float).T.reshape(-1)
        else:
            sampled = np.asarray(
                afterglow.spectral_flux(plan['eval_times'], plan['eval_frequencies']),
                dtype=float,
            )
        return self._finish_band(plan, sampled)

    def _band_plan(self, afterglow, band, times, params):
        """Quadrature, attenuation and the (t, nu) samples one band needs.

        Split from :meth:`integrate_spectral_bandpass` (2026-12-23) so that
        :meth:`model_bandpasses` can evaluate the samples of every band in ONE
        afterglow call. VegasAfterglow solves the blast-wave dynamics once per
        call, so per-band calls repeated that solve for every filter; with the
        2.0.8 time-grid fix the result no longer depends on how requests are
        grouped (verified to <= 2.6e-4 per band; see
        reports/vegas208_verification).
        """
        response = self.band_response(band)
        if response is None:
            raise ValueError(f'No verified response curve for {band!r}.')

        times = np.atleast_1d(np.asarray(times, dtype=float))
        wavelength, weights = response.quadrature(None)
        if self.bandpass_refine:
            wavelength, weights = self._refined_attenuation_quadrature(
                response, wavelength, weights, params, band
            )
        # A model with hard spectral kinks (``sharp = True``, e.g. the boosted
        # fireball) cannot be interpolated between compressed nodes to 0.1%
        # by any interpolant, so it is evaluated at every quadrature node.
        full_resolution = self.bandpass_nodes is None or bool(
            getattr(afterglow, 'sharp', False)
        )
        attenuation = self._node_extinction(
            1.0e4 / wavelength, params, band=band
        )
        transmitted_weight = weights * attenuation
        if full_resolution:
            sample_wavelength = wavelength
        else:
            if (self.bandpass_node_placement == 'transmitted'
                    and transmitted_weight.sum() > 0.0
                    and self.bandpass_nodes < wavelength.size):
                # Nodes at quantiles of the TRANSMITTED photon weight, so
                # they follow the photons when absorption leaves only a red
                # leak or one side of a Lyman break (see __init__).
                compressed_wavelength, _ = quantile_nodes(
                    wavelength, transmitted_weight, self.bandpass_nodes
                )
            else:
                compressed_wavelength, _ = response.quadrature(
                    self.bandpass_nodes
                )
            # Keep both response tails. They matter when sharp absorption or
            # strong UV extinction makes a weak optical red leak dominate.
            sample_wavelength = np.unique(np.concatenate((
                wavelength[:1], compressed_wavelength, wavelength[-1:]
            )))
        frequencies = C_ANGSTROM_PER_SECOND / sample_wavelength
        return {
            'band': band, 'times': times, 'wavelength': wavelength,
            'weights': weights, 'attenuation': attenuation,
            'sample_wavelength': sample_wavelength,
            'full_resolution': full_resolution,
            'eval_times': np.repeat(times, sample_wavelength.size),
            'eval_frequencies': np.tile(frequencies, times.size),
        }

    def _finish_band(self, plan, sampled):
        """Interpolate the sampled intrinsic spectrum and form the band sum."""
        times = plan['times']
        sample_wavelength = plan['sample_wavelength']
        wavelength = plan['wavelength']
        sampled_intrinsic = np.asarray(sampled, dtype=float).reshape(
            times.size, sample_wavelength.size
        )
        if plan['full_resolution']:
            intrinsic = sampled_intrinsic
        else:
            if np.any(sampled_intrinsic <= 0.0):
                raise ValueError('Bandpass model flux must be positive.')
            log_sample = np.log(sample_wavelength)
            log_target = np.log(wavelength)
            if self.bandpass_interpolation == 'cubic' and log_sample.size >= 4:
                intrinsic = np.exp(CubicSpline(
                    log_sample, np.log(sampled_intrinsic), axis=1
                )(log_target))
            else:
                intrinsic = np.exp(np.asarray([
                    np.interp(log_target, log_sample, np.log(row))
                    for row in sampled_intrinsic
                ]))

        return np.sum(
            intrinsic * plan['attenuation'][np.newaxis, :]
            * plan['weights'][np.newaxis, :],
            axis=1,
        )

    def _attenuation_breakpoints(self, z, params):
        """Observed-frame wavelengths [A] where enabled attenuation steps."""
        steps = []
        extinction = params.get('extinction') or {}
        x_range = getattr(self.ext_model, 'x_range', None)
        if self.source_extinction_model == 'trotter2011':
            if extinction.get('av_source_frame') is not None:
                steps += [(1.0 + z) * 1.0e4 / TROTTER_X_MAX_INV_MICRON,
                          (1.0 + z) * 1.0e4 / TROTTER_X_MIN_INV_MICRON]
        elif extinction.get('ebv_source_frame') is not None and x_range is not None:
            steps += [(1.0 + z) * 1.0e4 / float(x) for x in x_range]
        if extinction.get('ebv_milky_way') is not None and x_range is not None:
            steps += [1.0e4 / float(x) for x in x_range]
        steps += list(hydrogen_step_wavelengths(
            z, igm_model=self.igm_absorption_model,
            host_model=self.host_hi_absorption_model,
        ))
        if self.host_hi_absorption_model == 'trotter2011':
            # Centre of the host damping profile (continuous but with a zero).
            steps.append(LYMAN_ALPHA_ANGSTROM * (1.0 + z))
        return np.unique(np.asarray(steps, dtype=float))

    def _refined_attenuation_quadrature(self, response, wavelength, weights,
                                        params, band):
        """Split quadrature cells that contain an attenuation step or whose
        transmission changes steeply across the cell (see __init__)."""
        cell_wl, _, lower, upper = response.quadrature_cells()
        if cell_wl.shape != wavelength.shape or not np.allclose(cell_wl, wavelength):
            raise RuntimeError('quadrature_cells disagrees with quadrature.')
        z = float((params.get('model') or {}).get('z') or 0.0)
        steps = self._attenuation_breakpoints(z, params)
        contains_step = np.zeros(wavelength.size, dtype=bool)
        if steps.size:
            first_after_lower = np.searchsorted(steps, lower, side='right')
            candidate = steps[np.minimum(first_after_lower, steps.size - 1)]
            contains_step = (first_after_lower < steps.size) & (candidate < upper)
        # Adjacent cells share an edge; evaluate each distinct edge once.
        edges, index = np.unique(np.concatenate((lower, upper)), return_inverse=True)
        t_edges = self._node_extinction(1.0e4 / edges, params, band=band)
        t_lower = t_edges[index[:lower.size]]
        t_upper = t_edges[index[lower.size:]]
        with np.errstate(divide='ignore', invalid='ignore'):
            change = np.abs(np.log(t_upper) - np.log(t_lower))
        one_side_dark = (t_lower == 0.0) != (t_upper == 0.0)
        steep = one_side_dark | (np.isfinite(change) & (change > self.bandpass_refine_tolerance))
        return refine_photon_cells(
            wavelength, weights, lower, upper, contains_step | steep,
            steps, self.bandpass_refine_subdivisions,
            response_convention=response.response_convention,
        )

    def _node_extinction(self, wave_numbers, params, band=None):
        """Return dust and neutral-hydrogen attenuation at filter nodes."""
        return (
            self._node_source_attenuation(wave_numbers, params, band=band)
            * self._node_milky_way_attenuation(wave_numbers, params)
        )

    def _node_source_attenuation(self, wave_numbers, params, band=None):
        """Return source-dust plus IGM/host-H-I attenuation."""
        wave_numbers = np.asarray(wave_numbers, dtype=float)
        attenuation = np.ones_like(wave_numbers)
        model = params.get('model') or {}
        extinction = params.get('extinction') or {}
        absorption = params.get('absorption') or {}
        z = float(model.get('z') or 0.0)

        if self.source_extinction_model == 'trotter2011':
            av_source = extinction.get('av_source_frame')
            if av_source is not None:
                attenuation *= trotter_source_attenuation(
                    (1.0 + z) * wave_numbers, extinction
                )
        else:
            ebv_source = extinction.get('ebv_source_frame')
            if ebv_source is not None:
                rv = extinction.get('rv_source_frame') or 3.1
                attenuation *= self._model_extinction(
                    {'init': {'Rv': rv}, 'eval': {'Ebv': ebv_source}},
                    (1.0 + z) * wave_numbers,
                )

        if (
            self.igm_absorption_model != 'none'
            or self.host_hi_absorption_model != 'none'
        ):
            # Wavelength-dependent H I transmission at every node (no
            # per-filter scalar; see jetfit.core.hydrogen_absorption).
            attenuation *= hydrogen_transmission(
                1.0e4 / wave_numbers,
                z,
                igm_model=self.igm_absorption_model,
                host_model=self.host_hi_absorption_model,
                nhi_host_cm2=absorption.get('nhi_host'),
            )

        return attenuation

    def _node_milky_way_attenuation(self, wave_numbers, params):
        """Return Milky-Way foreground attenuation at observer wavelengths."""
        wave_numbers = np.asarray(wave_numbers, dtype=float)
        attenuation = np.ones_like(wave_numbers)
        extinction = params.get('extinction') or {}
        ebv_mw = extinction.get('ebv_milky_way')
        if ebv_mw is not None:
            rv = extinction.get('rv_milky_way') or 3.1
            attenuation *= self._model_extinction(
                {'init': {'Rv': rv}, 'eval': {'Ebv': ebv_mw}},
                wave_numbers,
            )
        return attenuation

    def model_extinction(self, modeled, params, skip_mask=None):
        """
        Corrects the afterglow flux, ``modeled``, for dust extinction,
        neutral-hydrogen absorption, and host galaxy contributions.

        Applies the corrections in the order:
            1. Source-frame dust extinction.
            2. Intergalactic and host H I absorption.
            3. Host galaxy contribution.
            4. Milky Way dust extinction.

        Parameters
        ----------
        modeled : np.array
            The modeled flux.

        params : dict
            The dict returned from `Parameters.samples_to_dict`.

        Returns
        -------
        np.ndarray of float
            The extinguished and host galaxy corrected flux.
        """
        all_pos = np.asarray(self.obs.extinguishable, dtype=bool)
        skip_mask = (
            np.zeros(np.asarray(all_pos).shape, dtype=bool)
            if skip_mask is None else np.asarray(skip_mask, dtype=bool)
        )
        if skip_mask.shape != all_pos.shape:
            raise ValueError('skip_mask must match the included observation rows.')
        pos = all_pos & ~skip_mask
        wn = self.obs.as_arrays.wave_numbers[pos]

        # Extinction params TEMP!
        z = params.get('model').get('z')
        ext = params.get('extinction') or {}
        absorption = params.get('absorption') or {}
        ebv_mw = ext.get('ebv_milky_way')

        # Apply source-frame extinction
        if self.source_extinction_model == 'trotter2011':
            if ext.get('av_source_frame') is not None:
                modeled[pos] *= trotter_source_attenuation((1 + z) * wn, ext)
        else:
            ebv_sf = ext.get('ebv_source_frame')
            if ebv_sf is not None:
                p = {'init': {'Rv': ext.get('rv_source_frame') or 3.1}, 'eval': {'Ebv': ebv_sf}}
                pc = self._subset_precomputed_extinction(self.ext_sf_pc, all_pos, pos)
                modeled[pos] *= self._model_extinction(p, (1 + z) * wn, pc)

        # Gas attenuation applies to spectral flux even outside the dust law's
        # historical wavelength mask. Rows already integrated through a
        # verified response are skipped because the same transmission was
        # evaluated inside their bandpass integral.
        if (
            self.igm_absorption_model != 'none'
            or self.host_hi_absorption_model != 'none'
        ):
            spectral = np.asarray(
                getattr(self.obs.as_arrays, 'sflux_loc', all_pos), dtype=bool
            )
            gas_pos = spectral & ~skip_mask
            # Monochromatic rows: the same wavelength-dependent transmission,
            # evaluated at each row's own catalogue wavelength.
            gas_wn = self.obs.as_arrays.wave_numbers[gas_pos]
            modeled[gas_pos] *= hydrogen_transmission(
                1.0e4 / gas_wn,
                z,
                igm_model=self.igm_absorption_model,
                host_model=self.host_hi_absorption_model,
                nhi_host_cm2=absorption.get('nhi_host'),
            )

        # Additive host-galaxy terms (``host_flux_convention``):
        #   'intrinsic' -- DEFAULT. The documented historical definition
        #                  (commit e6a8198d, 2025-06-11, model_extinction
        #                  docstring: "1. Source-frame dust extinction.
        #                  2. Host galaxy contribution. 3. Milky Way dust
        #                  extinction."): the host term is added before
        #                  Galactic extinction, so the Milky Way dims it like
        #                  the afterglow. Monochromatic rows: MW at the row
        #                  wavelength (unchanged from all historical fits).
        #                  Integrated rows: response-averaged MW transmission
        #                  (host taken flat in F_nu across the band).
        #   'observed'  -- alternative: the host term is an observed flux
        #                  density added after every attenuation, both paths.
        hosts = params.get('host') if self.obs.hosts is not None else None
        convention = self.host_flux_convention
        if hosts and convention != 'observed':
            for name, corr in hosts.items():
                rows = np.asarray(self.obs.hosts[name], dtype=bool)
                add = np.full(rows.sum(), float(corr))
                if convention == 'intrinsic' and ebv_mw is not None:
                    integrated_rows = skip_mask[rows]
                    if np.any(integrated_rows):
                        bands = np.asarray(self.obs.as_arrays.bands)[rows]
                        for band in np.unique(bands[integrated_rows]):
                            response = self.band_response(band)
                            nodes, weights = response.quadrature(None)
                            mw = self._node_milky_way_attenuation(1.0e4 / nodes, params)
                            sel = integrated_rows & (bands == band)
                            add[sel] *= float(np.sum(weights * mw))
                modeled[np.flatnonzero(rows)] += add

        # Apply Milky Way extinction
        if ebv_mw is not None:
            p = {'init': {'Rv': ext.get('rv_milky_way') or 3.1}, 'eval': {'Ebv': ebv_mw}}
            pc = self._subset_precomputed_extinction(self.ext_mw_pc, all_pos, pos)
            modeled[pos] *= self._model_extinction(p, wn, pc)

        if hosts and convention == 'observed':
            for name, corr in hosts.items():
                modeled[np.asarray(self.obs.hosts[name], dtype=bool)] += corr

        # return corrected flux.
        return modeled

    @staticmethod
    def _subset_precomputed_extinction(values, all_pos, selected_pos):
        if values is None:
            return None
        values = np.asarray(values)
        selected_within_extinguishable = selected_pos[np.asarray(all_pos, dtype=bool)]
        if values.shape[0] != selected_within_extinguishable.size:
            raise ValueError('Precomputed extinction does not match observation mask.')
        return values[selected_within_extinguishable]

    def _model_extinction(self, p, wn, pc=None):
        """Evaluate a dust law only over its calibrated wavelength domain.

        Filter responses can have low-throughput tails outside a dust law's
        published range. Those nodes retain unit dust transmission rather
        than extrapolating the law or invalidating the entire passband. Gas
        attenuation is evaluated separately and is not clipped here.
        """
        # Return the pre-computed extinction
        if pc is not None: return pc

        wave_numbers = np.asarray(wn, dtype=float)
        scalar = wave_numbers.ndim == 0
        wave_numbers = np.atleast_1d(wave_numbers)
        attenuation = np.ones_like(wave_numbers)
        valid = np.isfinite(wave_numbers)
        x_range = getattr(self.ext_model, 'x_range', None)
        if x_range is not None:
            valid &= (
                (wave_numbers >= float(x_range[0]))
                & (wave_numbers <= float(x_range[1]))
            )
        if np.any(valid):
            attenuation[valid] = self.ext_model(
                **p.get('init')).extinguish(
                    wave_numbers[valid], **p.get('eval')
                )
        return float(attenuation[0]) if scalar else attenuation


def log_prior_fn(theta, params) -> float:
    """
    Evaluates the natural log of the priors.

    Parameters
    ----------
    theta : np.ndarray of float, with length of ``params.fitting``
        The sampled MCMC parameter values.

    params : Parameters
        MCMC parameter container.

    Returns
    -------
    float
        The log of the evaluated priors.
    """
    lp = 0

    for i, p in enumerate(params.fitting):
        if np.isinf(prior := p.prior.evaluate(theta[i])):
            return -np.inf

        if prior != 0:
            lp += np.log(prior)

    p_dict = params.samples_to_dict(theta)
    
    ext = p_dict.get('extinction')
    if ext is not None and 'c2' in ext:
        dust_prior = trotter_dust_prior.log_prior(ext)
        if not np.isfinite(dust_prior):
            return -np.inf
        lp += dust_prior
        
    absorption = p_dict.get('absorption')
    if params.igm_absorption_model == 'trotter2011' and absorption is not None:
        igm_prior = trotter_igm_prior.log_prior(absorption)
        if not np.isfinite(igm_prior):
            return -np.inf
        lp += igm_prior

    m_dict = p_dict.get('model')
    if m_dict is not None and 'n_inside' in m_dict and 'n_bubble' in m_dict:
        n_in_param = next((p for p in params.fitting if p.category == 'model' and p.name == 'n_inside'), None)
        if n_in_param is not None:
            n_in = float(m_dict['n_inside'])
            n_bub = float(m_dict['n_bubble'])
            if not (np.isfinite(n_in) and np.isfinite(n_bub) and n_bub > 0.0 and 0.0 < n_in <= 0.5 * n_bub):
                return -np.inf
            prior = n_in_param.prior
            if hasattr(prior, 'lower') and hasattr(prior, 'upper'):
                lo = float(prior.lower)
                upper = float(prior.upper)
                scale_val = getattr(n_in_param.scale, 'value', n_in_param.scale)
                cap = float(np.log10(0.5 * n_bub)) if str(scale_val) == 'log' else 0.5 * n_bub
                hi_eff = min(upper, cap)
                if not np.isfinite(hi_eff) or hi_eff <= lo:
                    return -np.inf
                lp -= float(np.log(hi_eff - lo))

    return lp


def log_likelihood_fn(theta, params, models) -> float:
    """
    Calculates the natural log of the likelihood.

    Parameters
    ----------
    theta : np.ndarray of float, with length of ``params.fitting``
        The MCMC sampled values.

    params : Parameters
        The MCMC parameter container.

    models : MCMCModels
        The MCMC models container.

    Returns
    -------
    float or -np.inf
        The log of the likelihood if the parameters were valid.
        Else, -np.inf.
    """
    p = params.samples_to_dict(theta)
    m = p.get('model') or {}

    # Cheap physical guards to avoid expensive model calls for clearly
    # invalid proposals (important for long PT runs).
    eps_e = m.get('eps_e')
    eps_b = m.get('eps_b')
    if (
        eps_e is not None
        and eps_b is not None
        and np.isfinite(eps_e)
        and np.isfinite(eps_b)
        and (eps_e + eps_b) >= 1.0
    ):
        return -np.inf

    p_idx = m.get('p')
    if p_idx is not None and np.isfinite(p_idx) and p_idx < 2.0:
        return -np.inf

    theta_c = m.get('theta_c')
    if theta_c is not None and np.isfinite(theta_c) and theta_c <= 0.0:
        return -np.inf

    lf0 = m.get('lf0')
    if lf0 is not None and np.isfinite(lf0) and lf0 <= 1.0:
        return -np.inf
    gamma0_core_avg = m.get('Gamma_0_core_avg')
    if (
        gamma0_core_avg is not None
        and np.isfinite(gamma0_core_avg)
        and gamma0_core_avg <= 1.0
    ):
        return -np.inf

    # Model the observed afterglow
    modeled = models.model(p)

    # Reject any non-finite model evaluation before downstream transforms.
    if not np.all(np.isfinite(modeled)):
        if os.environ.get('JETFIT_DEBUG_NAN_MODELED', '0') == '1':
            print("Non-finite modeled flux encountered.")
        return -np.inf

    # Apply calibration offsets
    modeled = calibration_offsets(
        modeled, p.get('offsets'), models.obs.offsets
    )

    # Format the slop (if using)
    s = slop(p.get('slop'), models.obs)

    chi2 = chi_squared(modeled, models.obs, s)  # type: ignore
    if not np.isfinite(chi2):
        if os.environ.get('JETFIT_DEBUG_NAN_MODELED', '0') == '1':
            print("Non-finite chi-squared encountered.")
        return -np.inf

    # return log likelihood
    return -0.5 * chi2


def log_posterior_fn(theta, params, models) -> float:
    """
    Calculates the natural log of the posterior
    probability.

    The posterior probability is the probability of
    the parameters, ``theta``, given the evidence X
    denoted by p(theta | X).

    Parameters
    ----------
    theta : np.ndarray of float, with length of ``params.fitting``
        The MCMC sampled values.

    params : Parameters
        The MCMC parameter container.

    models : MCMCModels
        The MCMC models container.

    Returns
    -------
    float
        The natural log of the posterior.
    """
    if np.isfinite(lp := log_prior_fn(theta, params)):
        ll = log_likelihood_fn(theta, params, models)

        if np.isfinite(ll):
            return lp + ll

    return -np.inf


def calibration_offsets(modeled, offsets, pos) -> np.ndarray:
    """
    Applies calibration offsets to the modeled values.

    Parameters
    ----------
    modeled : np.ndarray of float
        The modeled values.

    offsets : dict
        Key value pairs of ``CalGroup`` and offset values [mag].

    pos : dict
        The calibration positions.

    Returns
    -------
    np.ndarray
        The modeled values with applied offsets.
    """
    if offsets is not None:
        for name, offset in offsets.items():
            modeled[pos[name]] *= 10.0 ** -(0.4 * offset)
    return modeled


def slop(s, obs) -> float | np.ndarray | None:
    """
    Formats for slop to the modeled data.

    Parameters
    ----------
    s : float or dict
        The slop value or grouped slop values.

    obs : Observation
        The observational data.

    Returns
    -------
    float or np.ndarray or None
        The slop value(s).
    """
    if isinstance(s, (int, float)):
        return s

    elif isinstance(s, dict):
        res = np.empty(obs.length)

        for name, val in s.items():
            res[obs.slops[name]] = val

        return res


def chi_squared(modeled, obs, slops=None) -> float:
    """
    Calculates the combined chi-squared between
    the modeled and observational data for both
    the flux and spectral indices.

    The flux chi-squared calculation uses a so-
    called chi-squared effective which utilizes
    a slop parameter. Spectral indices use the
    standard chi-squared formulation.

    Parameters
    ----------
    modeled : np.ndarray of float
        The modeled or predicted values.

    obs : Observation
        The observational data.

    slops : float or np.ndarray of float, optional
        The slop value(s).

    Returns
    -------
    float
        The combined chi-squared value.
    """

    # Handle flux and indices the same
    if slops is None:
        return utils.chi_squared(
            modeled,
            obs.as_arrays.values,
            obs.as_arrays.errors,
        )

    # Chi-squared for flux (uses slop)
    flux_mask = obs.flux_loc

    cs_flux = utils.chi_squared(
        modeled[flux_mask],
        obs.as_arrays.values[flux_mask],
        obs.as_arrays.errors[flux_mask],
        slops if isinstance(slops, float) else slops[flux_mask]
    )

    # Chi-squared for spectral indices (does not use slop)
    index_mask = obs.sindex_loc

    if not index_mask.any():
        return cs_flux

    cs_indices = utils.chi_squared(
        modeled[index_mask],
        obs.as_arrays.values[index_mask],
        obs.as_arrays.errors[index_mask],
    )

    # return combined chi-squared
    return cs_flux + cs_indices
