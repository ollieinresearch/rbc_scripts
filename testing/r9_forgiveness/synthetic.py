"""Tests of the tail fits (:mod:`.tails`) on functions with known singularities.

Pass/fail (from the R9 prompt's done_when)
    * Fourier: f(x) = sinh(a) / (cosh(a) - cos(2 pi x / L)), the periodic Poisson kernel,
      has poles at distance d = a L / (2 pi) from the real axis and coefficients exactly
      2 exp(-k d) (k = 2 pi m / L). L = 2, d = 0.01, first 512 modes (N_x = 1024). The fit
      must recover d within 2%.
    * Chebyshev: f(x) = d^2 / ((x - x0)^2 + d^2) on [-1, 1] with x0 = 0.5, d = 0.02 (x units),
      first 512 degrees, transformed exactly as Dedalus does
      (:func:`rbc.spectra.core.chebyshev_forward`) from a 4x finer Gauss grid. The fit must recover ln rho within 2% of
      the exact ln |x + sqrt(x^2 - 1)|, x = x0 + i d.

Robustness (reported, not pass/fail)
    * branch point: ((x - x0)^2 + d^2)^(1/2), amplitudes ~ n^(-3/2) rho^(-n): a prefactor,
      so the p = 0 fit is biased (:mod:`.tails`, point 4) and the p-free fit is not;
    * a mixture of widths: the time mean of Poisson-kernel spectra with d log-normal
      (median 0.01, sigma_ln 0.3), as time-averaging does; the fit returns an effective d
      between the smallest and the median, and ``range_sens`` grows;
    * multiplicative noise: the Fourier test with 10% log-normal noise on every E.
"""
from __future__ import annotations

import numpy as np

from rbc.spectra import core as cs
from . import common, tails

TOL_PCT = 2.0
#: The test functions are sampled on this many times more points than modes kept, so the
#: coefficients are the function's own (aliasing ~ exp(-k d) at 2 k_max is negligible). A
#: simulation's coefficients are its state, not samples of a finer function, so the real
#: spectra have no such aliasing; sampling at exactly N points would add
#: exp(-a (N - m)) to mode m and flatten the last ~10% of modes.
OVERSAMPLE = 4


def fourier_spectrum(d: float, L: float = 2.0, N: int = 1024, f=None) -> tuple[np.ndarray, np.ndarray]:
    """Energy per Fourier mode of a function sampled on N points of a period L.

    Parameters
    ----------
    d : float
        Pole distance of the Poisson kernel (used when ``f`` is None).
    L : float, optional
        Period.
    N : int, optional
        Modes kept: N/2 (as for an N-point Dedalus grid).
    f : callable, optional
        Function of x to transform instead of the Poisson kernel.

    Returns
    -------
    m : numpy.ndarray
        Mode indices 0 .. N/2 - 1.
    E : numpy.ndarray
        Energy per mode, as :mod:`rbc.spectra.core` defines it (w = 1/2 for m > 0).
    """
    M = OVERSAMPLE * N
    x = L * np.arange(M) / M
    if f is None:
        a = 2 * np.pi * d / L
        y = np.sinh(a) / (np.cosh(a) - np.cos(2 * np.pi * x / L))
    else:
        y = f(x)
    c = cs.realfourier_forward(y, 0)
    a_k, b_k = c[0::2][:N // 2], c[1::2][:N // 2]
    w = np.where(np.arange(len(a_k)) == 0, 1.0, 0.5)
    return np.arange(len(a_k), dtype=float), w * (a_k ** 2 + b_k ** 2)


def cheb_spectrum(f, N: int = 512) -> tuple[np.ndarray, np.ndarray]:
    """Energy per Chebyshev degree of f on [-1, 1], from Dedalus' Gauss grid.

    Parameters
    ----------
    f : callable
        Function of x in [-1, 1].
    N : int, optional
        Modes.

    Returns
    -------
    n : numpy.ndarray
        Degrees 0 .. N - 1.
    E : numpy.ndarray
        c_n^2 / pi.
    """
    x = cs.chebyshev_grid(OVERSAMPLE * N, (-1.0, 1.0))
    c = cs.chebyshev_forward(f(x), 0)[:N]
    return np.arange(N, dtype=float), c ** 2 / np.pi


def run(plot: bool = True) -> dict:
    """Run every synthetic test and write ``out/synthetic.{txt,json}`` and a figure.

    Parameters
    ----------
    plot : bool, optional
        Write ``figures/synthetic.pdf``.

    Returns
    -------
    dict
        Per test: exact value, fitted values and pass flags; ``passed`` (both required tests).
    """
    rng = np.random.default_rng(common.SEED)
    L, d = 2.0, 0.01
    res, curves = {}, {}

    m, E = fourier_spectrum(d, L)
    fit = tails.fit_tail(m, E, 2 * np.pi / L)
    err = 100 * (fit["rate"] - d) / d
    res["fourier"] = dict(exact=d, fit=fit["rate"], fit_p=fit["rate_p"], p=fit["p"], err_pct=err,
                          range_sens=fit["range_sens"], n_fit=fit["n_fit"], passed=abs(err) <= TOL_PCT)
    curves["fourier"] = (m, E, fit)

    x0, dx, N = 0.5, 0.02, 512
    n, E = cheb_spectrum(lambda x: dx ** 2 / ((x - x0) ** 2 + dx ** 2), N)
    exact = float(tails.lnrho_exact((x0 + 1) / 2, dx / 2))
    fit = tails.fit_tail(n, E, 1.0)
    err = 100 * (fit["rate"] - exact) / exact
    res["chebyshev"] = dict(exact=exact, interior=float(tails.lnrho_interior((x0 + 1) / 2, dx / 2)), fit=fit["rate"],
                            fit_p=fit["rate_p"], p=fit["p"], err_pct=err, range_sens=fit["range_sens"],
                            n_fit=fit["n_fit"], passed=abs(err) <= TOL_PCT)
    curves["chebyshev"] = (n, E, fit)

    n, E = cheb_spectrum(lambda x: np.sqrt((x - x0) ** 2 + dx ** 2), N)
    fit = tails.fit_tail(n, E, 1.0)
    res["branch_point"] = dict(exact=exact, fit=fit["rate"], fit_p=fit["rate_p"], p=fit["p"],
                               err_pct=100 * (fit["rate"] - exact) / exact,
                               err_p_pct=100 * (fit["rate_p"] - exact) / exact, range_sens=fit["range_sens"])
    curves["branch_point"] = (n, E, fit)

    ds = d * np.exp(0.3 * rng.standard_normal(200))
    Es = np.array([fourier_spectrum(di, L)[1] for di in ds])
    m, E = fourier_spectrum(d, L)[0], Es.mean(axis=0)
    fit = tails.fit_tail(m, E, 2 * np.pi / L)
    res["mixture"] = dict(d_median=float(np.median(ds)), d_min=float(ds.min()), d_p05=float(np.percentile(ds, 5)),
                          fit=fit["rate"], fit_p=fit["rate_p"], range_sens=fit["range_sens"],
                          rate_f={str(k): v for k, v in fit["rate_f"].items()})
    curves["mixture"] = (m, E, fit)

    m, E = fourier_spectrum(d, L)
    E = E * np.exp(0.1 * rng.standard_normal(E.size))
    fit = tails.fit_tail(m, E, 2 * np.pi / L)
    res["noise"] = dict(exact=d, fit=fit["rate"], err_pct=100 * (fit["rate"] - d) / d, range_sens=fit["range_sens"])

    res["passed"] = bool(res["fourier"]["passed"] and res["chebyshev"]["passed"])
    f, c = res["fourier"], res["chebyshev"]
    lines = ["R9 synthetic tests of the tail fits (testing/r9_forgiveness/synthetic.py)", "",
             f"Rule: upper {tails.FRACTION:g} of the modes, envelope {tails.ENVELOPE} modes, p = 0; tolerance {TOL_PCT:g}%", "",
             "Required",
             f"  Fourier Poisson kernel, L = {L:g}, N_x = 1024: d exact {f['exact']:.6g}, fitted {f['fit']:.6g} "
             f"({f['err_pct']:+.3f}%), p-free {f['fit_p']:.6g}; {'PASS' if f['passed'] else 'FAIL'}",
             f"  Chebyshev Lorentzian x0 = 0.5, d = 0.02 (x units), N = 512: ln rho exact {c['exact']:.6g} "
             f"(interior approx. {c['interior']:.6g}), fitted {c['fit']:.6g} ({c['err_pct']:+.3f}%); "
             f"{'PASS' if c['passed'] else 'FAIL'}", "",
             "Robustness (not pass/fail)",
             f"  branch point: p = 0 fit {res['branch_point']['fit']:.6g} ({res['branch_point']['err_pct']:+.2f}%), "
             f"p free {res['branch_point']['fit_p']:.6g} ({res['branch_point']['err_p_pct']:+.2f}%, p = {res['branch_point']['p']:.2f})",
             f"  mixture of widths: median d {res['mixture']['d_median']:.5g}, 5th pct {res['mixture']['d_p05']:.5g}, "
             f"min {res['mixture']['d_min']:.5g}; fitted {res['mixture']['fit']:.5g}, range_sens {res['mixture']['range_sens']:.3f}",
             f"  10% noise: fitted {res['noise']['fit']:.6g} ({res['noise']['err_pct']:+.2f}%), "
             f"range_sens {res['noise']['range_sens']:.3f}", "",
             f"Overall: {'PASS' if res['passed'] else 'FAIL'}"]
    common.write_text("synthetic", lines)
    common.write_json("synthetic", res)
    if plot:
        _plot(curves)
    return res


def _plot(curves: dict) -> None:
    """Spectra of the synthetic tests with the fitted ranges and lines."""
    import matplotlib.pyplot as plt
    common.use_style()
    fig, axs = plt.subplots(1, len(curves), figsize=(4 * len(curves), 3.4))
    for ax, (name, (n, E, fit)) in zip(axs, curves.items()):
        ax.semilogy(n, E, color="0.4", lw=1)
        idx = fit["idx"]
        if len(idx):
            ax.semilogy(n[idx], E[idx], color="k", lw=2.2)
        ax.set_title(f"{name}: rate {fit['rate']:.4g}")
        ax.set_xlabel("mode")
    axs[0].set_ylabel("E")
    common.save(fig, "synthetic")
