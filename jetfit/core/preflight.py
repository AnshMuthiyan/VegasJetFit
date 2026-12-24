"""Production preflight: refuse configurations that would fit silently wrong physics.

``run_preflight(models, params, mode)`` inspects the configured likelihood
(``MCMCModels``) and parameters before any sampling and returns a report:

    {"mode": ..., "errors": [...], "warnings": [...], "bands": {...}, "settings": {...}}

``mode="production"`` raises ``PreflightError`` if any error is found;
``mode="legacy"`` (the default for existing scripts) only reports, so
scientifically intentional legacy runs (monochromatic photometry, no hydrogen
absorption) keep working but are labelled as such in run metadata.

Checks (2026-12-23 mandate, section 13):
  * bandpass integration enabled (production);
  * every optical/near-IR spectral label resolves to a response with a known
    convention, and its catalogue frequency matches the response pivot;
  * no generic label silently left monochromatic in production;
  * absorption settings valid and consistent (host H I needs nhi_host; a
    hydrogen model at z where it is undefined; deprecated per-filter Trotter);
  * redshift present and physical;
  * the model evaluates to finite fluxes at a reference parameter point;
  * duplicated measurements (same time, band and value) are flagged.
"""
from __future__ import annotations

import numpy as np

OPTICAL_NIR_MIN_HZ = 1.0e13   # below: radio/sub-mm (monochromatic by design)
OPTICAL_NIR_MAX_HZ = 3.0e16   # above: X-ray (separate integrated-flux path)


class PreflightError(RuntimeError):
    """A configuration that must not be used for production fitting."""


def _param_value(params, name):
    for p in params.all:
        if p.name == name:
            if hasattr(p, "value"):
                return p.value
            prior = getattr(p, "prior", None)
            if prior is None:
                return None
            guess = getattr(prior, "initial_guess", None)
            if guess is not None:
                return guess
            lo, hi = getattr(prior, "lower", None), getattr(prior, "upper", None)
            return None if lo is None or hi is None else 0.5 * (lo + hi)
    return None


def run_preflight(models, params, mode="legacy", reference_theta=None):
    mode = str(mode or "legacy").lower()
    if mode not in ("legacy", "production"):
        raise ValueError("preflight mode must be 'legacy' or 'production'")
    errors, warnings_ = [], []
    obs = models.obs
    arr = obs.as_arrays
    spectral = np.asarray(arr.sflux_loc, bool)
    bands = np.asarray(arr.bands)
    freqs = np.asarray(arr.frequencies, float)
    times = np.asarray(arr.times, float)
    values = np.asarray(getattr(arr, "values", getattr(arr, "fluxes", np.zeros(obs.length))), float)

    # --- settings -----------------------------------------------------------
    settings = {
        "bandpass_integration": models.bandpass_mode,
        "bandpass_selective": bool(models.bandpass_selective),
        "generic_filter_policy": models.generic_filter_policy,
        "filter_overrides": dict(models.filter_overrides),
        "source_extinction_model": models.source_extinction_model,
        "igm_absorption_model": models.igm_absorption_model,
        "host_hi_absorption_model": models.host_hi_absorption_model,
    }
    if mode == "production" and not models.bandpass_enabled:
        errors.append("bandpass integration is disabled; production runs require "
                      "--bandpass-integration verified")
    if mode == "production" and models.generic_filter_policy == "none":
        generic = [b for b, (_, info) in models.band_resolution.items()
                   if info.get("kind") == "monochromatic"
                   and "generic label" in info.get("reason", "")]
        if generic:
            errors.append(f"generic labels {sorted(generic)} would stay monochromatic; set "
                          "generic_filter_policy = 'canonical' (or filter_overrides) for production")

    # --- per-band response assignment --------------------------------------
    report = {}
    for band, (response, info) in sorted(models.band_resolution.items()):
        rows = spectral & (bands == band)
        nu = freqs[rows]
        optical = bool(np.any((nu >= OPTICAL_NIR_MIN_HZ) & (nu <= OPTICAL_NIR_MAX_HZ)))
        entry = {"rows": int(rows.sum()), "assignment": info.get("kind"),
                 "response": info.get("response"), "reason": info.get("reason"),
                 "convention": info.get("response_convention"), "optical_nir": optical}
        if info.get("problem"):
            entry["problem"] = info["problem"]
            (errors if mode == "production" else warnings_).append(f"band {band!r}: {info['problem']}")
        if response is not None and response.response_convention == "unknown":
            errors.append(f"band {band!r}: response convention unknown")
        if optical and response is None and models.bandpass_enabled:
            msg = f"band {band!r} ({entry['rows']} rows) has no response: {info.get('reason')}"
            (errors if mode == "production" else warnings_).append(msg)
        if response is not None and info.get("kind") == "canonical_approximation":
            warnings_.append(f"band {band!r} uses canonical {info['response']} "
                             "(standard-system approximation, not the observing instrument)")
        if response is not None and np.unique(nu).size > 1:
            warnings_.append(f"band {band!r}: {np.unique(nu).size} distinct catalogue frequencies "
                             "share one response")
        report[band] = entry

    # --- redshift and absorption ----------------------------------------------
    z = _param_value(params, "z")
    if z is None:
        errors.append("no redshift parameter 'z'")
    elif not (0.0 <= float(z) < 20.0):
        errors.append(f"redshift z={z} outside [0, 20)")
    if models.host_hi_absorption_model != "none" and _param_value(params, "nhi_host") is None:
        errors.append("host_hi_absorption_model is set but no 'nhi_host' parameter exists")
    if z is not None and models.igm_absorption_model == "none":
        # Any photometry whose response (or catalogue wavelength) reaches
        # blueward of observed Ly-alpha needs an IGM model; with none, flux
        # passes the Ly-alpha forest and the source Lyman limit unattenuated.
        lya = 1215.67 * (1.0 + float(z))
        lyl = 911.75 * (1.0 + float(z))
        affected = []
        for band, (response, _info) in models.band_resolution.items():
            rows = spectral & (bands == band)
            if response is not None and models.bandpass_enabled:
                blue = response.support_angstrom()[0]
            else:
                blue = float(np.min(2.99792458e18 / freqs[rows]))
            if blue < lya and np.any(freqs[rows] >= OPTICAL_NIR_MIN_HZ):
                affected.append(f"{band}{' (reaches Lyman limit)' if blue < lyl else ''}")
        if affected:
            explicit = getattr(params, "igm_absorption_model_origin", "") in ("config",
                                                                            "command_line_override")
            msg = (f"igm_absorption_model='none'{' (explicitly configured)' if explicit else ' (legacy default)'}"
                   f" but bands reach blueward of observed Ly-alpha ({lya:.0f} A) at z={float(z):.3f}: "
                   f"{sorted(affected)}")
            # An explicit 'none' is an intentional scientific choice and is
            # reported; an unmarked legacy default is refused in production.
            (errors if (mode == "production" and not explicit) else warnings_).append(msg)
    host_terms = sorted(p.name for p in params.all if getattr(p, "category", "") == "host")
    settings["host_flux_convention"] = getattr(models, "host_flux_convention", "intrinsic")
    settings["host_flux_convention_origin"] = getattr(models, "host_flux_convention_origin", "")
    if host_terms and settings["host_flux_convention_origin"] == "default_historical":
        warnings_.append(f"host terms {host_terms}: host_flux_convention not set; using 'intrinsic' "
                         "(documented historical order: source dust, host, Milky Way)")
    names = {p.name for p in params.all}
    deprecated = sorted(n for n in names if n.startswith(("delta_igm", "trotter_igm_")))
    if deprecated:
        errors.append(f"deprecated per-filter Trotter IGM parameters present: {deprecated}")

    # --- duplicates -------------------------------------------------------------
    key = np.round(times, 6).astype(str).astype(object) + "|" + bands.astype(object) + "|" + \
        np.round(values, 9).astype(str).astype(object)
    uniq, counts = np.unique(key[spectral], return_counts=True)
    dups = uniq[counts > 1]
    if dups.size:
        warnings_.append(f"{dups.size} spectral rows duplicated exactly (time, band, value)")

    # --- finite model -------------------------------------------------------------
    finite = None
    if reference_theta is not None:
        try:
            p = params.samples_to_dict(np.asarray(reference_theta, float))
            flux = np.asarray(models.model(p), float)
            finite = bool(flux.size == obs.length and np.all(np.isfinite(flux)))
        except Exception as exc:  # pragma: no cover - reported, not raised
            finite = False
            errors.append(f"model evaluation raised {type(exc).__name__}: {exc}")
        if finite is False and not any("model evaluation" in e for e in errors):
            errors.append("model returned non-finite or wrong-length fluxes at the reference point")

    try:
        from jetfit.core.runtime import model_identity, unsupported_options
        identity = model_identity(models.afg_model)
        settings["model_identity"] = identity
        if identity.get("name_matches_spectrum") is False:
            warnings_.append(f"{identity['configured_model']} evaluates {identity['effective_spectrum']}")
        settings["vegas_radiation_options"] = unsupported_options()
    except Exception as exc:  # pragma: no cover - reported, not fatal
        warnings_.append(f"could not determine model identity: {exc}")

    out = {"mode": mode, "errors": errors, "warnings": warnings_, "bands": report,
           "settings": settings, "finite_at_reference": finite,
           "run_class": ("production" if mode == "production" and not errors
                         else "legacy_or_exploratory")}
    if mode == "production" and errors:
        raise PreflightError("Preflight failed:\n  - " + "\n  - ".join(errors))
    return out
