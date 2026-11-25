"""Nusselt and Reynolds numbers of one run, with statistical-convergence diagnostics.

Writes ``outputs/nusselt.json``; the readable reports built from it (``observables`` and
``integrity``) are written by :mod:`rbc.analysis.report`. Usage::

    python -m rbc.analysis.nusselt RUN_DIR [--t0 T | --t0 auto] [--t1 T]

In free-fall units, with ⟨·⟩ the volume average and an overline the time average over
the window [t0, t1], three exact identities give Nu in a statistically steady state::

    Nu = 1 + sqrt(Ra Pr) ⟨wT⟩ = ⟨|∇T|²⟩ = 1 + Pr ⟨|ω|²⟩,     Re = sqrt(Ra/Pr ⟨|u|²⟩).

The plate fluxes Nu_bot = -∂T/∂z(0) and Nu_top = -∂T/∂z(1), from the horizontally
averaged temperature profile, are a fourth estimate; they are reported but not part of
the convergence rule.

Convergence is judged on Nu - 1 from ⟨wT⟩ and from ``⟨|∇T|²⟩`` only (``CONVERGENCE_QOI``;
on ⟨wT⟩ alone for runs made with the Dedalus v2 scripts, which wrote no ``⟨|∇T|²⟩``: see
:mod:`rbc.legacy`, whose running time integrals are turned into interval means first).
The vorticity identity is computed and reported but not checked: ``⟨|ω|²⟩`` is dominated by
the smallest scales, which can be under-resolved while the velocity and temperature
spectra, and so the heat transport, are not. Its difference from ⟨wT⟩ is reported as
``vort_diff_pct``, a resolution diagnostic rather than a convergence one.

Convergence diagnostics (see the "Statistical convergence" page of the documentation):

``spread_pct``
    largest difference of Nu - 1 between the three equal sections of the window, in
    percent of Nu - 1 (the group's original rule: below 1% for ⟨wT⟩ and ``⟨|∇T|²⟩``).
``se``
    standard error of the time mean by overlapping batch means: blocks of length
    L = T / ``n_blocks``, at least ``BLOCK_TAU`` integrated autocorrelation times long
    (between ``N_BLOCKS_MIN`` and ``N_BLOCKS_MAX`` blocks), started at every sample. Every
    test below uses it. ``se_nbm`` is the ordinary (non-overlapping) batch-means value,
    for comparison.
``se_tau``, ``tau_int``, ``n_eff``
    the integrated autocorrelation time (Sokal's automatic window), the standard error it
    implies, and n_eff = T / (2 tau_int). ``tau_int`` sets the block length and the
    record-length test; ``se_tau`` is reported for comparison only. It overestimates the
    error for ⟨wT⟩: Nu_wT(t) = Nu_vort(t) + sqrt(Ra Pr) dK/dt exactly, and the
    derivative's autocorrelation integrates to zero only through negative lobes that the
    window cuts off, while it contributes only sqrt(Ra Pr) ΔK / T to the mean.
``p_sections``
    chi-square test that the three section means differ only by sampling noise.
``drift_z``
    linear trend of the block means over the window divided by its standard error.
``block_r1``
    correlation between neighbouring (non-overlapping) block means. For blocks longer
    than the correlation, block_r1 ≈ tau_1 / (2 L) with tau_1 the centroid of the
    autocorrelation function, and batch means underestimates the variance of the mean by
    the factor 1 + 2 block_r1, whatever the shape of the autocorrelation. With 10 to 20
    blocks its own scatter (about 1 / sqrt(n_blocks)) hides any bias that matters, so it
    is reported only: a value near 0 does not show that the blocks are long enough.
``t0_mser``
    MSER-5 estimate of where the initial transient ends (White 1997), the later of the
    two checked identities.
``plate_imbalance_z``
    mean of Nu_bot - Nu_top over the window divided by its standard error. In a
    steady state it vanishes, since d⟨T⟩/dt = kappa (Nu_bot - Nu_top). Reported only.
``converged``
    the original thirds-within-1% rule, reported and flagged when it disagrees;
    ``converged_stat`` the statistical rule (thresholds in ``CRITERIA``), which decides
    whether a run counts as converged everywhere (:func:`rbc.cases.is_converged`).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid

from rbc import io, legacy
from rbc.cases import parse_run_path

N_SECTIONS = 3
#: Batch means: blocks at least BLOCK_TAU integrated autocorrelation times long, and between
#: N_BLOCKS_MIN and N_BLOCKS_MAX of them. With n_eff >= 50 (T >= 100 tau_int), 10 blocks of
#: 10 tau_int always fit.
BLOCK_TAU, N_BLOCKS_MIN, N_BLOCKS_MAX = 10, 10, 20
QOI = {  # task -> (Nu from time-mean of task, label)
    "avg_wT": (lambda m, Ra, Pr: 1 + np.sqrt(Ra * Pr) * m, r"$\langle wT\rangle$"),
    "avg_grad_T_sq": (lambda m, Ra, Pr: m, r"$\langle|\nabla T|^2\rangle$"),
    "avg_vorticity_sq": (lambda m, Ra, Pr: 1 + Pr * m, r"$\langle|\omega|^2\rangle$"),
}
#: Identities whose convergence is checked (``converged``, ``converged_stat``, the MSER
#: window start and ``qoi_spread_pct``). The vorticity identity is reported only.
CONVERGENCE_QOI = ("avg_wT", "avg_grad_T_sq")
#: Thresholds of the statistical convergence rule (``converged_stat``); the standard error
#: is the batch-means one.
CRITERIA = dict(rel_se=0.005, n_eff=50, p_sections=0.01, drift_z=3.0)


def section_bounds(t: np.ndarray, n: int) -> list[tuple[int, int]]:
    """Split a time series into equal-duration sections.

    Parameters
    ----------
    t : numpy.ndarray
        Increasing sample times.
    n : int
        Number of sections.

    Returns
    -------
    list of tuple of int
        Inclusive ``(i0, i1)`` index pairs; neighbouring sections share an endpoint.
    """
    edges = t[0] + (t[-1] - t[0]) * np.arange(1, n) / n
    idx = np.searchsorted(t, edges)
    return list(zip(np.r_[0, idx], np.r_[idx, len(t) - 1]))


def tmean(t: np.ndarray, x: np.ndarray, i0: int = 0, i1: int | None = None) -> float:
    """Trapezoidal time average of ``x`` between samples ``i0`` and ``i1``.

    Parameters
    ----------
    t, x : numpy.ndarray
        Sample times and values.
    i0, i1 : int, optional
        Inclusive index range (default: the whole series).

    Returns
    -------
    float
        The time average.
    """
    i1 = len(t) - 1 if i1 is None else i1
    s = slice(i0, i1 + 1)
    return trapezoid(x[s], t[s]) / (t[i1] - t[i0])


def run_params(run: Path, f_tasks: dict) -> tuple[float, float]:
    """Ra and Pr of a run, from its directory name or else from the analysis tasks.

    Parameters
    ----------
    run : pathlib.Path
        Run directory (``.../ra1e8/pr1e0/108_Gam2_2``).
    f_tasks : dict
        Loaded analysis tasks; ``"Ra"`` and ``"Pr"`` are used if the path does not parse.

    Returns
    -------
    tuple of float
        ``(Ra, Pr)``.
    """
    p = parse_run_path(run)
    if p:
        return 10.0 ** p["log_ra"], 10.0 ** p["log_pr"]
    return float(np.ravel(f_tasks["Ra"])[-1]), float(np.ravel(f_tasks["Pr"])[-1])


def _uniform(t: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, float]:
    """Resample onto a uniform grid at the median sample spacing (writes are
    nearly uniform: they land on the first step after each analysis interval)."""
    dt = float(np.median(np.diff(t)))
    tu = np.arange(t[0], t[-1] + 0.5 * dt, dt)
    return np.interp(tu, t, x), dt


def autocorr_time(t: np.ndarray, x: np.ndarray, c: float = 5.0) -> tuple[float, float]:
    """Integrated autocorrelation time and the standard error of the time mean.

    With rho(s) the autocorrelation function, tau_int = ∫₀^∞ rho(s) ds, and for a
    record of length T, Var(mean) ≈ 2 tau_int Var(x) / T. The sum is truncated at the
    smallest window W with W ≥ c tau_int(W) (Sokal 1997), which balances the bias of
    stopping early against the noise of summing the tail of rho.

    Parameters
    ----------
    t, x : numpy.ndarray
        Sample times and values (near-uniform spacing).
    c : float, optional
        Window constant (5 is the usual choice).

    Returns
    -------
    tau_int : float
        Integrated autocorrelation time, in simulation time units.
    se : float
        Standard error of the time mean of ``x``.
    """
    W, taus, var, n, dt = tau_curve(t, x)
    if W.size == 0:
        return float("nan"), float("nan")
    ok = W / dt >= c * taus
    tau = float(taus[np.argmax(ok)] if ok.any() else taus[-1])
    tau = max(tau, 0.5)
    return tau * dt, float(np.sqrt(2 * tau * var / n))


def tau_curve(t: np.ndarray, x: np.ndarray):
    """Running integrated autocorrelation time tau(W) = 1/2 + sum_{k=1}^{W} rho_k.

    tau_int is its limit for large W. A series that contains the time derivative of a
    bounded quantity has a rho with negative lobes, and tau(W) then rises to a peak and
    falls back; a plain correlated series levels off.

    Parameters
    ----------
    t, x : numpy.ndarray
        Sample times and values.

    Returns
    -------
    W : numpy.ndarray
        Window lengths, in time units (dt, 2 dt, ...).
    taus : numpy.ndarray
        tau(W) in samples (multiply by ``dt`` for time units).
    var : float
        Variance of the series.
    n : int
        Number of (uniform) samples.
    dt : float
        Sample spacing.
    """
    xu, dt = _uniform(t, x)
    n = xu.size
    y = xu - xu.mean()
    var = float(y @ y / n)
    if n < 4 or var == 0:
        return np.array([]), np.array([]), var, n, dt
    f = np.fft.rfft(y, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    return np.arange(1, n, dtype=float) * dt, 0.5 + np.cumsum(acf[1:]), var, n, dt


def n_blocks(T: float, tau: float) -> int:
    """Number of batch-means blocks for a window of length ``T``.

    Parameters
    ----------
    T : float
        Window length.
    tau : float
        Integrated autocorrelation time (same units).

    Returns
    -------
    int
        floor(T / (BLOCK_TAU tau)), clipped to [N_BLOCKS_MIN, N_BLOCKS_MAX].
    """
    if not (np.isfinite(tau) and tau > 0):
        return N_BLOCKS_MIN
    return int(np.clip(np.floor(T / (BLOCK_TAU * tau)), N_BLOCKS_MIN, N_BLOCKS_MAX))


def batch_means(t: np.ndarray, y: np.ndarray, n: int) -> tuple[float, np.ndarray, np.ndarray]:
    """Standard error of the time mean from ``n`` equal-duration blocks.

    If the blocks are much longer than the correlation time, their means are nearly
    independent with variance S(0) / L, where S(0) is the spectral density of ``y`` at
    zero frequency and L the block length, and std(block means) / sqrt(n) estimates the
    standard error of the whole mean, sqrt(S(0) / T). A term that is the time derivative
    of a bounded quantity B adds only ΔB / L to each block mean, so it barely counts.
    The estimate itself is uncertain by about 1 / sqrt(2 (n - 1)).

    Parameters
    ----------
    t, y : numpy.ndarray
        Sample times and values.
    n : int
        Number of blocks.

    Returns
    -------
    se : float
        Standard error of the time mean.
    means : numpy.ndarray
        Block means.
    centres : numpy.ndarray
        Block mid-times.
    """
    bounds = section_bounds(t, n)
    means = np.array([tmean(t, y, a, b) for a, b in bounds])
    centres = np.array([0.5 * (t[a] + t[b]) for a, b in bounds])
    return float(means.std(ddof=1) / np.sqrt(n)), means, centres


def obm_se(t: np.ndarray, y: np.ndarray, n: int) -> float:
    """Standard error of the time mean by overlapping batch means.

    Blocks of length L = T / n start at every sample with room for a whole block; with
    Ȳ_a their means and Ȳ the mean of the window, se² = mean_a (Ȳ_a - Ȳ)² / (n - 1)
    (Meketon & Schmeiser 1984, written for continuous time). It has the same leading bias
    as :func:`batch_means` with ``n`` blocks and, for many blocks, 2/3 of the variance of
    se²; its own relative uncertainty is about 1 / sqrt(3 (n - 1)).

    Parameters
    ----------
    t, y : numpy.ndarray
        Sample times and values.
    n : int
        Number of block lengths in the window (L = T / n).

    Returns
    -------
    float
        Standard error of the time mean.
    """
    T = t[-1] - t[0]
    L = T / n
    F = np.concatenate([[0.0], cumulative_trapezoid(y, t)])
    m = int(np.searchsorted(t, t[-1] - L, side="right"))
    means = (np.interp(t[:m] + L, t, F) - F[:m]) / L
    return float(np.sqrt(np.mean((means - F[-1] / T) ** 2) / (n - 1)))


def lag1(means: np.ndarray) -> float:
    """Correlation between neighbouring block means.

    Parameters
    ----------
    means : numpy.ndarray
        Block means in time order.

    Returns
    -------
    float
        sum (m_i - m̄)(m_{i+1} - m̄) / sum (m_i - m̄)², or NaN for fewer than 3 blocks
        or constant means.
    """
    d = means - means.mean()
    den = float(d @ d)
    return float(d[:-1] @ d[1:] / den) if means.size >= 3 and den > 0 else float("nan")


def mser_curve(t: np.ndarray, x: np.ndarray, batch: int = 5, max_frac: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    """MSER-5 statistic as a function of the candidate start time (White 1997).

    The series is averaged in batches of ``batch`` samples (after resampling to at
    most ~5000 batches); for each candidate start d the statistic
    Σ_{i≥d} (x_i - x̄_d)² / (n - d)² is computed over the first ``max_frac`` of the
    record. It balances the bias of keeping transient data against the variance of
    discarding steady data; its minimizer is the MSER-5 truncation point.

    Parameters
    ----------
    t, x : numpy.ndarray
        Sample times and values over the whole run.
    batch : int, optional
        Samples per batch.
    max_frac : float, optional
        Largest fraction of the record that may be discarded.

    Returns
    -------
    starts : numpy.ndarray
        Candidate start times.
    stat : numpy.ndarray
        The statistic at each (empty arrays if the record has fewer than 10 batches).
    """
    xu, dt = _uniform(t, x)
    stride = max(1, xu.size // (5000 * batch))
    xu, dt = xu[::stride], dt * stride
    nb = xu.size // batch
    if nb < 10:
        return np.array([]), np.array([])
    xb = xu[: nb * batch].reshape(nb, batch).mean(axis=1)
    rev = xb[::-1]
    k = np.arange(1, nb + 1)
    s1 = np.cumsum(rev)[::-1]
    s2 = np.cumsum(rev ** 2)[::-1]
    n_rem = k[::-1]
    stat = (s2 - s1 ** 2 / n_rem) / n_rem ** 2
    dmax = max(1, int(max_frac * nb))
    return t[0] + np.arange(dmax) * batch * dt, stat[:dmax]


def mser(t: np.ndarray, x: np.ndarray, batch: int = 5, max_frac: float = 0.5) -> float:
    """Truncation point for the initial transient by MSER-5 (White 1997).

    Parameters
    ----------
    t, x : numpy.ndarray
        Sample times and values over the whole run.
    batch : int, optional
        Samples per batch.
    max_frac : float, optional
        Largest fraction of the record that may be discarded.

    Returns
    -------
    float
        Suggested start time of the averaging window: the minimizer of
        :func:`mser_curve` (the record's start if it is too short).
    """
    starts, stat = mser_curve(t, x, batch, max_frac)
    return float(starts[np.argmin(stat)]) if stat.size else float(t[0])


def blocking(t: np.ndarray, y: np.ndarray, num: int = 24) -> tuple[np.ndarray, ...]:
    """Batch-means standard error as a function of block length (a blocking plot).

    For blocks much shorter than the correlation time the block means are correlated
    and the estimate is too small; it rises with the block length and levels off once
    the blocks are effectively independent (Flyvbjerg & Petersen 1989). The plateau is
    the standard error. A curve still rising at the longest blocks means a timescale
    comparable to the window: run longer.

    Parameters
    ----------
    t, y : numpy.ndarray
        Sample times and values in the averaging window.
    num : int, optional
        Number of block counts tried, geometrically spaced from 4 blocks to a quarter of
        the samples (at most 4000).

    Returns
    -------
    length : numpy.ndarray
        Block lengths (time units).
    se : numpy.ndarray
        Standard error of the mean for each.
    se_err : numpy.ndarray
        Its own uncertainty, se / sqrt(2 (n - 1)) for n blocks.
    """
    T = t[-1] - t[0]
    n_max = max(4, min(t.size // 4, 4000))
    ns = np.unique(np.geomspace(4, n_max, num).astype(int))[::-1]
    se = np.array([batch_means(t, y, int(n))[0] for n in ns])
    return T / ns, se, se / np.sqrt(2 * (ns - 1))


def wall_gradient_weights(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Linear functionals giving dT/dz at z = 0 and z = 1 from values at the nodes.

    The profile is represented by its Chebyshev interpolant through the nodes,
    T(ζ) = Σ c_k T_k(ζ) with ζ = 2z - 1, so c = V⁻¹ T for the Vandermonde matrix V.
    Since T_k'(±1) = (±1)^(k+1) k², dT/dz(wall) = 2 d·c = (2 V⁻ᵀ d)·T.

    Parameters
    ----------
    z : numpy.ndarray
        Node heights in [0, 1] (any order).

    Returns
    -------
    tuple of numpy.ndarray
        Weights ``(w0, w1)`` with dT/dz(0) = w0 @ T and dT/dz(1) = w1 @ T.
    """
    zeta = 2 * np.asarray(z, float) - 1
    n = zeta.size
    V = np.polynomial.chebyshev.chebvander(zeta, n - 1)
    k = np.arange(n, dtype=float)
    d0 = (-1.0) ** (k + 1) * k ** 2
    d1 = k ** 2
    return 2 * np.linalg.solve(V.T, d0), 2 * np.linalg.solve(V.T, d1)


def plate_fluxes(run: Path, t0: float, t1: float) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Time series of the plate Nusselt numbers from ``horizontal_analysis``.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    t0, t1 : float
        Time window.

    Returns
    -------
    tuple of numpy.ndarray or None
        ``(t, Nu_bot, Nu_top)``, or None if the profiles are not available.
    """
    hdir = run / "horizontal_analysis"
    if not hdir.exists():
        return None
    try:
        t, d = io.load_series(hdir, ["avg_T"], t0, t1)
        z = io.task_grid(hdir, "avg_T")
    except (FileNotFoundError, KeyError, IndexError):
        return None
    if z is None or t.size < 3:
        return None
    w0, w1 = wall_gradient_weights(z)
    T = d["avg_T"].reshape(t.size, -1)
    return t, -(T @ w0), -(T @ w1)


def _stats(t: np.ndarray, y: np.ndarray, value: float, scale: float) -> dict:
    """Convergence statistics of one Nu (or Re) series ``y`` with mean ``value``;
    relative quantities are relative to ``scale`` (Nu - 1 for Nu). Every test uses the
    overlapping batch-means standard error (:func:`obm_se`)."""
    from scipy.stats import chi2
    T = t[-1] - t[0]
    sec = np.array([tmean(t, y, a, b) for a, b in section_bounds(t, N_SECTIONS)])
    tau, se_t = autocorr_time(t, y)
    nb = n_blocks(T, tau)
    se_b, blk, tc = batch_means(t, y, nb)
    se = obm_se(t, y, nb)
    r1 = lag1(blk)
    # each third has variance N_SECTIONS se^2 if the thirds are independent
    chi = float(np.sum((sec - sec.mean()) ** 2) / (N_SECTIONS * se ** 2)) if se > 0 else np.inf
    sb = se_b * np.sqrt(nb)                          # standard deviation of one block mean
    if sb > 0:
        A = np.vstack([tc - tc.mean(), np.ones_like(tc)]).T / sb
        coef, *_ = np.linalg.lstsq(A, blk / sb, rcond=None)
        slope, slope_se = float(coef[0]), float(np.sqrt(np.linalg.inv(A.T @ A)[0, 0]))
    else:
        slope, slope_se = 0.0, 0.0
    return dict(value=value, sections=sec.tolist(),
                spread_pct=float(100 * np.ptp(sec) / scale),
                se=se, se_nbm=se_b, n_blocks=nb, block_len=float(T / nb), block_r1=r1,
                se_rel_uncertainty=float(1 / np.sqrt(3 * (nb - 1))),
                se_tau=float(se_t), tau_int=float(tau),
                n_eff=float(T / (2 * tau)) if tau > 0 else float("nan"),
                rel_se=float(se / scale),
                p_sections=float(chi2.sf(chi, N_SECTIONS - 1)),
                drift_pct=float(100 * slope * T / scale),
                drift_z=float(slope / slope_se) if slope_se > 0 else float("nan"))


def _passes(s: dict) -> bool:
    """Whether one series' statistics meet :data:`CRITERIA`."""
    c = CRITERIA
    return bool(s["rel_se"] <= c["rel_se"] and s["n_eff"] >= c["n_eff"]
                and s["p_sections"] >= c["p_sections"] and abs(s["drift_z"]) < c["drift_z"])


def compute(run: Path, t0: float | str = 0.0, t1: float = np.inf) -> tuple[dict, dict]:
    """Nu (three identities and the plates), Re and convergence diagnostics.

    Parameters
    ----------
    run : pathlib.Path
        Run directory containing ``analysis/`` (and optionally ``horizontal_analysis/``).
    t0 : float or "auto", optional
        Start of the averaging window; ``"auto"`` uses the MSER-5 estimate (the later of
        the checked Nu series).
    t1 : float, optional
        End of the averaging window.

    Returns
    -------
    res : dict
        Results written to ``outputs/nusselt.json``. Per identity (keys ``avg_wT``,
        ``avg_grad_T_sq`` and, if written, ``avg_vorticity_sq``): ``Nu``, ``sections``,
        ``spread_pct``, ``se``, ``se_nbm``, ``n_blocks``, ``block_len``, ``block_r1``,
        ``se_tau``,
        ``tau_int``, ``n_eff``, ``rel_se``, ``p_sections``, ``drift_pct``, ``drift_z``. Top level: ``Nu`` and ``Nu_se`` (the
        ⟨wT⟩ values), ``Re``, ``plates``, ``qoi_spread_pct`` (⟨wT⟩ against ``⟨|∇T|²⟩``),
        ``vort_diff_pct``, ``t0_mser``, ``converged``, ``converged_stat``,
        ``convergence_qoi`` (the identities checked; ⟨wT⟩ alone for a v2 run, whose
        ``qoi_spread_pct`` is then NaN) and ``format`` (``"v2"`` or ``"v3"``).
    series : dict
        Time series for the report figures (:mod:`rbc.analysis.report`): the window
        ``t``, the whole run ``t_all`` and ``nu_all``, per identity ``(instantaneous,
        running mean)``, ``avg_K`` and ``K_all``, ``tau``, ``t0_scan``, ``mser`` and
        ``blocking``.
    """
    tasks = list(QOI) + ["avg_K", "Ra", "Pr"]
    v2 = legacy.is_v2(run / "analysis")
    optional = ("avg_K", "Ra", "Pr", "avg_vorticity_sq") + (("avg_grad_T_sq",) if v2 else ())
    t_all, d_all = io.load_series(run / "analysis", tasks, optional=optional)
    dt_all = None
    if v2:      # running time integrals -> means over each output interval
        t_all, d_all, dt_all = legacy.to_rates(t_all, d_all)
    Ra, Pr = run_params(run, d_all)
    qois = [k for k in QOI if k in d_all]
    cq = [k for k in CONVERGENCE_QOI if k in d_all]
    nu_all = {k: QOI[k][0](d_all[k].ravel(), Ra, Pr) for k in qois}
    t0_mser = max(mser(t_all, nu_all[k]) for k in cq)
    if isinstance(t0, str):
        if t0 != "auto":
            raise ValueError(f"t0 must be a number or 'auto', not {t0!r}")
        t0 = t0_mser
    w = (t_all >= t0) & (t_all <= t1)
    t = t_all[w]
    if t.size < 2 * N_BLOCKS_MIN:
        raise ValueError(f"{run}: only {t.size} samples in [{t0}, {t1}]")

    res = dict(Ra=Ra, Pr=Pr, t_start=float(t_all[0]), t_end=float(t_all[-1]), t0=float(t[0]), t1=float(t[-1]),
               T_avg=float(t[-1] - t[0]), n_samples=int(t.size), t0_mser=float(t0_mser), criteria=CRITERIA,
               convergence_qoi=cq, format="v2" if v2 else "v3")
    series = dict(t=t, t_all=t_all, nu_all=nu_all)
    # the exact window mean: interval means weighted by length for v2, Simpson otherwise
    wmean = (lambda x: legacy.interval_mean(x, dt_all[w])) if v2 else (lambda x: tmean(t, x))
    for task in qois:
        f = QOI[task][0]
        x = d_all[task][w].ravel()
        y = f(x, Ra, Pr)
        nu = float(f(wmean(x), Ra, Pr))
        s = _stats(t, y, nu, nu - 1)
        s["Nu"] = s.pop("value")
        res[task] = s
        series[task] = (y, f(cumulative_trapezoid(x, t) / (t[1:] - t[0]), Ra, Pr))
    if "avg_K" in d_all:
        K = d_all["avg_K"][w].ravel()
        re_inst = np.sqrt(Ra / Pr * K)
        re = float(np.sqrt(Ra / Pr * wmean(K)))
        s = _stats(t, re_inst, re, re)
        s["Re"] = s.pop("value")
        res["Re"] = s
        series["avg_K"] = (K, np.sqrt(Ra / Pr * cumulative_trapezoid(K, t) / (t[1:] - t[0])))
        series["K_all"] = d_all["avg_K"].ravel()

    nus = np.array([res[k]["Nu"] for k in cq]) - 1
    res["Nu"] = res["avg_wT"]["Nu"]
    res["Nu_se"] = res["avg_wT"]["se"]
    res["qoi_spread_pct"] = float(100 * (nus.max() - nus.min()) / nus.mean()) if len(cq) > 1 else float("nan")
    if "avg_vorticity_sq" in res:
        res["vort_diff_pct"] = float(100 * (res["avg_vorticity_sq"]["Nu"] - res["Nu"]) / (res["Nu"] - 1))
    res["converged"] = bool(all(res[k]["spread_pct"] < 1.0 for k in cq))

    # plate fluxes: reported, not part of the convergence rule
    """
    pf = plate_fluxes(run, t[0], t[-1])
    if pf is not None:
        tp, nbot, ntop = pf
        diff = nbot - ntop
        tau_d, _ = autocorr_time(tp, diff)
        se_d, _, _ = batch_means(tp, diff, n_blocks(tp[-1] - tp[0], tau_d))
        imb = tmean(tp, diff)
        res["plates"] = dict(Nu_bot=float(tmean(tp, nbot)), Nu_top=float(tmean(tp, ntop)),
                             imbalance_pct=float(100 * imb / (res["Nu"] - 1)),
                             imbalance_z=float(imb / se_d) if se_d > 0 else float("nan"))
        series["plates"] = (tp, nbot, ntop)
    """
    res["converged_stat"] = bool(all(_passes(res[k]) for k in cq))
    series["tau"] = {}
    for k in cq:
        W, taus, _, _, dtu = tau_curve(t, series[k][0])
        series["tau"][k] = (W, taus * dtu)               # both in time units
    series["t0_scan"] = t0_scan(t_all, nu_all["avg_wT"], t[0], t1)
    series["mser"] = {k: mser_curve(t_all, nu_all[k]) for k in cq}
    series["blocking"] = {k: blocking(t, series[k][0]) for k in cq}
    return res, series


def scan_starts(a: float, s: float, m: float, n: int = 40) -> np.ndarray:
    """Start times of the start-time scan: ``n`` evenly spaced points with ``s`` on the grid.

    At most ``n // 2`` points lie before ``s`` (as many as fit after ``a``, at the same
    spacing) and the rest run from ``s`` to ``m``. With L points before ``s``, the spacing
    is d = (m - s)/(n - 1 - L), and they fit after ``a`` when L d <= s - a, that is
    L <= (n - 1)(s - a)/(m - a); L is the largest such integer, capped at ``n // 2``.

    Parameters
    ----------
    a : float
        Start of the record.
    s : float
        Start of the averaging window (on the grid).
    m : float
        Last start time.
    n : int, optional
        Number of start times.

    Returns
    -------
    numpy.ndarray
    """
    if m <= s:
        return np.array([s])
    L = min(n // 2, int(np.floor((n - 1) * (s - a) / (m - a) + 1e-9)))
    d = (m - s) / (n - 1 - L)
    return s + (np.arange(n) - L) * d


def t0_scan(t: np.ndarray, y: np.ndarray, t_ref: float, t1: float = np.inf,
            n: int = 40) -> tuple[np.ndarray, ...]:
    """Mean of ``y`` over [t0, t1] as a function of the window start t0, against the mean
    from the window start actually used, ``t_ref``.

    The windows are nested, so their errors are correlated. For t0 > t_ref,
    m(t0) - m(t_ref) = a/(a + b) (m_late - m_mid) with a = t0 - t_ref, b = t1 - t0 and the
    two stretches nearly independent; for t0 < t_ref the same holds with the early stretch
    [t0, t_ref] added. Either way the difference has standard deviation
    ``se sqrt(|t0 - t_ref| / (t1 - min(t0, t_ref)))``, with se the standard error of the mean
    over [t_ref, t1]. The band is zero at t_ref and widens away from it: a start late
    enough keeps the curve inside it to the right of t_ref, and a transient before t_ref
    takes it outside to the left.

    Parameters
    ----------
    t, y : numpy.ndarray
        Times and values over the whole run.
    t_ref : float
        Start of the averaging window used.
    t1 : float, optional
        End of every window.
    n : int, optional
        Number of start times (:func:`scan_starts`): up to n/2 before ``t_ref`` and the
        rest from ``t_ref`` to halfway between it and the end of the window.

    Returns
    -------
    tuple of numpy.ndarray
        ``(t0, mean, m_ref, sd)``: start times, the mean from each, the mean from
        ``t_ref`` (a 0-d array) and the standard deviation of each mean's difference
        from it.
    """
    m = t <= t1
    t, y = t[m], y[m]
    w = t >= t_ref
    tw, yw = t[w], y[w]
    ref = tw[0]
    starts = scan_starts(t[0], ref, ref + 0.5 * (t[-1] - ref), n)
    Tw = tw[-1] - tw[0]
    se_ref = obm_se(tw, yw, n_blocks(Tw, autocorr_time(tw, yw)[0]))
    m_ref = np.array(tmean(tw, yw))
    means = [tmean(t[t >= s], y[t >= s]) for s in starts]
    sd = se_ref * np.sqrt(np.abs(starts - ref) / (t[-1] - np.minimum(starts, ref)))
    return starts, np.array(means), m_ref, sd


def _t0_arg(v: str) -> float | str:
    """argparse type: a number or ``"auto"``."""
    return v if v == "auto" else float(v)


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.analysis.nusselt",
                                description="Nu and Re for one run, with convergence diagnostics.")
    p.add_argument("run", type=Path, help="run directory")
    p.add_argument("--t0", "--time", type=_t0_arg, default=0.0, dest="t0",
                   help="start of the averaging window, or 'auto' for the MSER-5 estimate")
    p.add_argument("--t1", "--end_time", type=float, default=0.0, dest="t1",
                   help="end of the averaging window (0 = end of the data)")
    return p


def main(argv=None) -> None:
    """Run :func:`compute` on one run directory and write ``outputs/nusselt.json``.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    run = a.run.resolve()
    res, series = compute(run, a.t0, a.t1 if a.t1 > 0 else np.inf)
    out = run / "outputs"
    out.mkdir(exist_ok=True)
    (out / "nusselt.json").write_text(json.dumps(res, indent=1))
    print(f"{run}: Nu = {res['Nu']:.6f} ± {res['Nu_se']:.2g}, converged = {res['converged']}, "
          f"converged_stat = {res['converged_stat']}")


if __name__ == "__main__":
    main()