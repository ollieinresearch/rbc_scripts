"""Exponential-tail fits of spectra: effective analyticity widths (hypothesis H-A).

Spectra follow :mod:`rbc.spectra.core`: ``E`` is the mean square carried by one
coefficient (Fourier mode index m, or Chebyshev degree n), summed over the other two
directions. Only the decay rate of the tail is used, so constant factors do not matter.

Fourier (x, y), period L, wavenumber k = 2 pi m / L
    A feature whose nearest complex singularity is a distance d from the real axis has
    coefficient amplitudes ~ exp(-k d), so E ~ exp(-2 d k) and
    ``ln E = a + p ln k - 2 d k``.
Chebyshev (z in [0, 1], x = 2 z - 1 in [-1, 1])
    Amplitudes ~ rho^(-n), with rho the Bernstein-ellipse parameter of the nearest
    singularity, so ``ln E = a + p ln n - 2 n ln rho``. For a singularity at
    x = x0 + i d_x, rho = |x + sqrt(x^2 - 1)| (the root with modulus > 1). In z units the
    feature has width d = d_x / 2.

Decades available at the cutoff (amplitude; energy is twice this)
    Fourier: D = k_max d / ln 10 = pi d / (h ln 10), with h = L / N.
    Chebyshev: D = N ln rho / ln 10. For d << 1 - |x0|, ln rho ~ d_x / sqrt(1 - x0^2)
    = d / sqrt(z0 (1 - z0)), so D ~ pi d / (h(z0) ln 10) with the local Gauss spacing
    h(z) = (pi / N) sqrt(z (1 - z)): the same formula as Fourier.

Fitting-range rule (fixed before looking at any run, tested in :mod:`.synthetic`)
    1. Cutoff: the last mode, unless the spectrum turns up at the end (pile-up above
       :data:`PILEUP_MAX` decades, measured as in :func:`rbc.spectra.core.decades`), in
       which case the fit stops at the minimum of the 3-mode running mean of log E.
    2. Envelope: the running maximum of ln E over :data:`ENVELOPE` modes. For a decaying
       exponential this shifts the curve by a constant number of modes and leaves the slope
       unchanged; it removes the zeros of an oscillating coefficient sequence (two
       conjugate singularities give rho^(-n) cos(n phi + psi)).
    3. Range: the upper fraction :data:`FRACTION` of the modes up to the cutoff
       (upper quarter). The upper eighth and upper half are fitted too; their spread is
       ``range_sens`` = |d(1/8) - d(1/2)| / d(1/4), a measure of curvature of the tail.
    4. Model: p = 0 (pure exponential) is the main fit. p free, over the upper half, is
       reported as a sensitivity check: over a narrow range ln k and k are nearly
       collinear, so p is poorly determined. If the true prefactor is k^p, the p = 0 fit returns
       d_fit ~ d - p / (2 k_mid), a relative bias of -p / (2 d k_mid).

Time-averaging a family exp(-2 k d(t)) weights the smallest d at large k, so the
time-mean tail is convex in (k, ln E); fits of every write are reported as well
(:func:`fit_writes`).
"""
from __future__ import annotations

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.optimize import brentq

LN10 = np.log(10.0)
#: Pile-up (decades) above which the fit stops before the last modes.
PILEUP_MAX = 0.1
#: Modes in the running maximum (envelope).
ENVELOPE = 7
#: Fraction of the resolved modes fitted (main fit) and the sensitivity fractions.
FRACTION = 0.25
SENS_FRACTIONS = (0.125, 0.5)
#: Fraction fitted with p free (wider, since ln k and k are nearly collinear over a short range).
P_FRACTION = 0.5
#: Smallest number of modes in a fit.
MIN_MODES = 8


def cutoff(n: np.ndarray, E: np.ndarray, tail_pts: int = 3) -> tuple[int, float]:
    """Last mode index used by the fit, and the pile-up of the spectrum.

    Parameters
    ----------
    n : numpy.ndarray
        Mode numbers (ascending).
    E : numpy.ndarray
        Time-mean spectrum.
    tail_pts : int, optional
        Window of the running mean (as in :func:`rbc.spectra.core.decades`).

    Returns
    -------
    end : int
        Index into ``n`` of the last mode fitted.
    pileup : float
        Mean log10 E of the last ``tail_pts`` modes minus the smallest running mean.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.where(E > 0, np.log10(E), np.nan)
    run = np.convolve(np.nan_to_num(L, nan=np.inf), np.ones(tail_pts) / tail_pts, mode="valid")
    i_min = int(np.argmin(run))
    last = L[-tail_pts:]
    pile = float(np.mean(last[np.isfinite(last)]) - run[i_min]) if np.isfinite(last).any() else np.nan
    end = len(n) - 1 if not pile > PILEUP_MAX else i_min + tail_pts // 2
    return end, pile


def envelope(lnE: np.ndarray, width: int = ENVELOPE) -> np.ndarray:
    """Centred running maximum along the last axis (windows truncated at the ends).

    Parameters
    ----------
    lnE : numpy.ndarray
        ln E, modes along the last axis (NaN allowed).
    width : int, optional
        Window length (odd).

    Returns
    -------
    numpy.ndarray
        Same shape as ``lnE``.
    """
    h = width // 2
    pad = [(0, 0)] * (lnE.ndim - 1) + [(h, h)]
    x = np.pad(np.where(np.isfinite(lnE), lnE, -np.inf), pad, constant_values=-np.inf)
    out = sliding_window_view(x, width, axis=-1).max(axis=-1)
    return np.where(np.isfinite(out), out, np.nan)


def fit_range(n: np.ndarray, end: int, fraction: float = FRACTION, n_min: int = 1) -> np.ndarray:
    """Indices of the modes fitted: the upper ``fraction`` of the modes up to ``end``.

    Parameters
    ----------
    n : numpy.ndarray
        Mode numbers.
    end : int
        Index of the last mode (:func:`cutoff`).
    fraction : float, optional
        Fraction of the modes ``n[n_min..end]``.
    n_min : int, optional
        Smallest mode number considered (1 skips the mean).

    Returns
    -------
    numpy.ndarray
        Integer indices, ascending.
    """
    lo_mode = n[end] - fraction * (n[end] - n_min)
    return np.where((n > lo_mode) & (np.arange(len(n)) <= end) & (n >= n_min))[0]


def _lsq(x: np.ndarray, y: np.ndarray, with_log: bool):
    """Least squares of y on (1, x[, ln x]); columns of y are separate fits.

    Returns the coefficient array (rows: const, x[, ln x]) and the residual RMS per column.
    """
    cols = [np.ones_like(x), x] + ([np.log(x)] if with_log else [])
    A = np.vstack(cols).T
    good = np.all(np.isfinite(y), axis=0) if y.ndim == 2 else np.all(np.isfinite(y))
    yy = np.where(np.isfinite(y), y, 0.0)
    coef, *_ = np.linalg.lstsq(A, yy, rcond=None)
    res = yy - A @ coef
    rms = np.sqrt(np.mean(res ** 2, axis=0))
    if y.ndim == 2:
        coef[:, ~good] = np.nan
        rms = np.where(good, rms, np.nan)
    elif not good:
        coef[:], rms = np.nan, np.nan
    return coef, rms


def fit_tail(n: np.ndarray, E: np.ndarray, scale: float) -> dict:
    """Decay rate of the exponential tail of one time-mean spectrum.

    Parameters
    ----------
    n : numpy.ndarray
        Mode numbers (Fourier index m or Chebyshev degree n), ascending.
    E : numpy.ndarray
        Spectrum.
    scale : float
        Converts a mode number to the variable of the exponential: 2 pi / L for Fourier
        (gives k), 1 for Chebyshev.

    Returns
    -------
    dict
        ``rate`` (the main fit's decay rate of the amplitude per unit of ``scale * n``:
        d for Fourier, ln rho for Chebyshev), ``rate_p`` (with p free) and ``p``,
        ``rate_f`` (dict fraction -> rate), ``range_sens``, ``rms`` (residual RMS of the main
        fit, in decades), ``n_lo``, ``n_hi``, ``n_fit``, ``end``, ``pileup``, ``idx``
        (fitted indices) and ``ok`` (bool, enough modes).
    """
    n = np.asarray(n, float)
    E = np.asarray(E, float)
    end, pile = cutoff(n, E)
    with np.errstate(divide="ignore", invalid="ignore"):
        env = envelope(np.where(E > 0, np.log(E), np.nan))
    out = dict(end=int(end), pileup=pile, rate_f={})
    for f in (FRACTION,) + SENS_FRACTIONS:
        idx = fit_range(n, end, f)
        if len(idx) < 3:
            out["rate_f"][f] = np.nan
            continue
        coef, rms = _lsq(scale * n[idx], env[idx], False)
        out["rate_f"][f] = -coef[1] / 2.0
        if f == FRACTION:
            out.update(rate=-coef[1] / 2.0, rms=float(rms / LN10), idx=idx, n_lo=float(n[idx[0]]),
                       n_hi=float(n[idx[-1]]), n_fit=int(len(idx)))
        if f == P_FRACTION:
            cp, _ = _lsq(scale * n[idx], env[idx], True)
            out.update(rate_p=-cp[1] / 2.0, p=float(cp[2]))
    out.setdefault("rate_p", np.nan)
    out.setdefault("p", np.nan)
    if "rate" not in out:
        out.update(rate=np.nan, rms=np.nan, idx=np.array([], int),
                   n_lo=np.nan, n_hi=np.nan, n_fit=0)
    r = out["rate"]
    a, b = (out["rate_f"].get(f, np.nan) for f in (SENS_FRACTIONS[0], SENS_FRACTIONS[1]))
    out["range_sens"] = float(abs(a - b) / r) if np.isfinite(r) and r != 0 else np.nan
    out["ok"] = bool(out["n_fit"] >= MIN_MODES and np.isfinite(r) and r > 0)
    return out


def fit_writes(n: np.ndarray, E_t: np.ndarray, scale: float, idx: np.ndarray) -> np.ndarray:
    """Decay rate of every write, over the modes the time-mean fit used.

    Parameters
    ----------
    n : numpy.ndarray
        Mode numbers.
    E_t : numpy.ndarray
        Spectra, shape (nt, n_modes).
    scale : float
        As in :func:`fit_tail`.
    idx : numpy.ndarray
        Fitted indices of the time-mean fit.

    Returns
    -------
    numpy.ndarray
        Rate per write (NaN where a write has a non-positive energy in the range).
    """
    if len(idx) < 3:
        return np.full(E_t.shape[0], np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        env = envelope(np.where(E_t > 0, np.log(E_t), np.nan))
    coef, _ = _lsq(scale * np.asarray(n, float)[idx], env[:, idx].T, False)
    return -coef[1] / 2.0


# ---------------------------------------------------------------------------
#  Bernstein ellipse, in z in [0, 1]
# ---------------------------------------------------------------------------

def lnrho_exact(z0, d):
    """ln rho of a singularity at z0 + i d (z in [0, 1]), exactly.

    Parameters
    ----------
    z0 : float or numpy.ndarray
        Height of the feature.
    d : float or numpy.ndarray
        Distance of the singularity from the real axis, in units of H.

    Returns
    -------
    float or numpy.ndarray
        ln |x + sqrt(x^2 - 1)| for x = (2 z0 - 1) + 2 i d, the root with modulus > 1.
    """
    x = (2 * np.asarray(z0, float) - 1) + 2j * np.asarray(d, float)
    s = np.sqrt(x * x - 1 + 0j)
    return np.log(np.maximum(np.abs(x + s), np.abs(x - s)))


def lnrho_interior(z0, d):
    """Interior approximation d / sqrt(z0 (1 - z0)) of :func:`lnrho_exact` (d << z0, 1 - z0)."""
    z0 = np.asarray(z0, float)
    return np.asarray(d, float) / np.sqrt(z0 * (1 - z0))


def d_from_lnrho(lnrho: float, z0: float) -> float:
    """Width d whose singularity at height z0 gives this ln rho (inverse of :func:`lnrho_exact`).

    Parameters
    ----------
    lnrho : float
        Measured ln rho (> 0).
    z0 : float
        Assumed height, in (0, 1).

    Returns
    -------
    float
        d in units of H (NaN if lnrho is not positive and finite).
    """
    if not (np.isfinite(lnrho) and lnrho > 0) or not 0 < z0 < 1:
        return np.nan
    f = lambda d: float(lnrho_exact(z0, d)) - lnrho
    hi = 1.0
    while f(hi) < 0:
        hi *= 4
    return float(brentq(f, 1e-14, hi, xtol=1e-15, rtol=1e-12))


def h_cheb(z, N: int):
    """Local Gauss-node spacing (pi / N) sqrt(z (1 - z)) at height z for N modes."""
    z = np.asarray(z, float)
    return np.pi / N * np.sqrt(z * (1 - z))


def decades_fourier(d, N, L: float):
    """Amplitude decades pi d N / (L ln 10) available at the cutoff of N Fourier modes."""
    return np.pi * np.asarray(d, float) * np.asarray(N, float) / (L * LN10)


def decades_cheb(lnrho, N):
    """Amplitude decades N ln rho / ln 10 available at the cutoff of N Chebyshev modes."""
    return np.asarray(N, float) * np.asarray(lnrho, float) / LN10
