"""Nu - 1 and Pe = Re Pr against Ra Pr, with their local exponents (figure ``ra_pr``).

In the limit Pr -> 0 at fixed Ra Pr, the Grossmann-Lohse equations (with the prefactors
of Stevens et al. 2013) lose their only viscous boundary-layer term, whose share of the
kinetic dissipation is about 3.2 Re^-1/2, and become

    (Nu - 1) Ra Pr = c2 Pe^3,    Nu - 1 = c3 Pe^1/2 + c4 Pe,

so Nu - 1 and Pe depend on Ra Pr alone: II_l (Nu - 1 ~ (Ra Pr)^1/5, Pe ~ (Ra Pr)^2/5)
where the c3 term dominates, IV_l ((Ra Pr)^1/2 for both) where c4 does. This figure tests
that collapse:

Top row: (Nu - 1)/(Ra Pr)^1/2 = <wT> in free-fall units, and Pe/(Ra Pr)^1/2 =
u_rms/U_f, against Ra Pr, one colour per Pr; both are constant in IV_l. The dashed curve
is the Pr -> 0 limit above: for Nu it has no free parameter (redefining Re leaves Nu
unchanged); for Pe its shape is GL's but its prefactor is fitted to the points with
Pr <= 10^``--fit-pr-max`` (our Re is an rms value, GL's a wind Reynolds number).

Bottom row: the local exponents of Nu - 1 and of Pe, the Ra exponent at fixed Pr
(circles; beta, gamma_4) and the Pr exponent at fixed Ra (squares; alpha, gamma_3 + 1),
each a two-point secant (:func:`rbc.plots.exponent_map.secants`) at the pair's midpoint
in Ra Pr, coloured by the midpoint's Pr. If the quantity depends on Ra Pr alone, both
equal its slope against Ra Pr, so all points fall on one curve; the dashed curve is the
slope of the Pr -> 0 limit, the grey lines its asymptotes (1/5 and 2/5, 1/2).

Error bars are one standard error from ``Nu_se`` and ``Re_se``. Usage::

    python -m rbc.plots.ra_pr
    python -m rbc.plots.ra_pr --fit-pr-max -2
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rbc import cases as rc
from rbc import style
from rbc.plots.exponent_map import secants

#: Grossmann-Lohse prefactors (Stevens, van der Poel, Grossmann & Lohse 2013).
C2, C3, C4 = 1.38, 0.487, 0.0252


def gl_limit(x_min: float, x_max: float, n: int = 400) -> dict:
    """The Pr -> 0 limit of the Grossmann-Lohse equations as a function of Ra Pr.

    Parameters
    ----------
    x_min, x_max : float
        log10 (Ra Pr) range.
    n : int, optional
        Samples.

    Returns
    -------
    dict
        ``x`` (log10 Ra Pr), ``nu1`` (Nu - 1), ``pe`` (Pe, GL's wind definition), and their
        local slopes ``s_nu1``, ``s_pe`` = d log / d log (Ra Pr). The curve is traced in
        Pe: Nu - 1 = c3 Pe^1/2 + c4 Pe and Ra Pr = c2 Pe^3/(Nu - 1), which increases with Pe.
    """
    lo, hi = -2.0, 8.0
    pe = np.logspace(lo, hi, 4000)
    nu1 = C3 * np.sqrt(pe) + C4 * pe
    x = np.log10(C2 * pe ** 3 / nu1)
    xs = np.linspace(x_min, x_max, n)
    lpe = np.interp(xs, x, np.log10(pe))
    lnu = np.interp(xs, x, np.log10(nu1))
    return dict(x=xs, nu1=10 ** lnu, pe=10 ** lpe, s_nu1=np.gradient(lnu, xs), s_pe=np.gradient(lpe, xs))


def prepare(df: pd.DataFrame) -> pd.DataFrame:
    """Ra Pr, the compensated quantities and their errors.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows (``log_ra``, ``log_pr``, ``Nu``, optionally ``Nu_se``, ``Re``, ``Re_se``).

    Returns
    -------
    pandas.DataFrame
        With ``x`` = log10 Ra Pr, ``Pe``, ``wT`` = (Nu - 1)/(Ra Pr)^1/2, ``urms`` =
        Pe/(Ra Pr)^1/2 and their errors ``wT_se``, ``urms_se`` (NaN without the columns).
    """
    d = df.copy()
    d["x"] = d["log_ra"] + d["log_pr"]
    root = 10 ** (0.5 * d["x"])
    pr = 10 ** d["log_pr"]
    d["wT"] = (d["Nu"] - 1) / root
    d["wT_se"] = (d["Nu_se"] if "Nu_se" in d else np.nan) / root
    if "Re" in d:
        d["Pe"] = d["Re"] * pr
        d["Pe_se"] = (d["Re_se"] if "Re_se" in d else np.nan) * pr
        d["urms"] = d["Pe"] / root
        d["urms_se"] = d["Pe_se"] / root
    return d


def colour_map(log_pr):
    """Colour of each log10 Pr, on a continuous scale over the data's range.

    Parameters
    ----------
    log_pr : array-like
        The values in the data.

    Returns
    -------
    tuple
        ``(cmap, norm)`` for :class:`matplotlib.cm.ScalarMappable`.
    """
    from matplotlib.colors import Normalize

    lp = np.asarray(log_pr, float)
    return plt.get_cmap("viridis"), Normalize(lp.min(), lp.max() if lp.max() > lp.min() else lp.min() + 1)


def compensated(ax, d, col, cmap, norm, curve=None, curve_label=""):
    """One compensated panel: a quantity against Ra Pr, one colour per Pr.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    d : pandas.DataFrame
        Output of :func:`prepare`.
    col : str
        ``wT`` or ``urms``.
    cmap, norm
        Output of :func:`colour_map`.
    curve : tuple of numpy.ndarray, optional
        ``(x, y)`` of the GL limit.
    curve_label : str, optional
    """
    for lp, g in d.groupby("log_pr"):
        g = g.sort_values("x")
        c = cmap(norm(lp))
        err = g[f"{col}_se"].to_numpy(float)
        ax.errorbar(10 ** g["x"], g[col], yerr=np.where(np.isfinite(err), err, 0), ls="none", marker="o", ms=3.5,
                    color=c, mec="k", mew=0.3, elinewidth=0.8, capsize=1.5, zorder=3)
    if curve is not None:
        ax.plot(10 ** curve[0], curve[1], "k--", lw=1, zorder=2)
        if curve_label:
            ax.text(0.97, 0.95, curve_label, transform=ax.transAxes, fontsize=6.5, color="0.2", ha="right", va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")


def exponents(ax, d, col, f, shift, cmap, norm, curve=None, guides=()):
    """One exponent panel: Ra and Pr secants against the midpoint's Ra Pr.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    d : pandas.DataFrame
        Output of :func:`prepare` (raw columns ``Nu``, ``Re`` and their ``_se``).
    col : str
        Column of the quantity (``Nu`` or ``Re``).
    f : callable
        Transform giving the quantity whose Ra exponent is drawn (Nu - 1, or Re).
    shift : float
        Added to the Pr exponent so both test the same slope (1 for Re, whose Pe = Re Pr).
    cmap, norm
        Output of :func:`colour_map`.
    curve : tuple of numpy.ndarray, optional
        ``(x, slope)`` of the GL limit.
    guides : sequence of tuple, optional
        ``(value, label)`` asymptotes drawn as thin grey lines.
    """
    for along, mk, fill, add in (("ra", "o", True, 0.0), ("pr", "s", False, shift)):
        pts = secants(d, col, f, along, errors=True)
        for lra, lpr, e, se in pts:
            c = cmap(norm(lpr))
            ax.errorbar(10 ** (lra + lpr), e + add, yerr=se if np.isfinite(se) else 0, marker=mk, ms=3.5, ls="none",
                        color=c, mfc=c if fill else "none", mec=c if not fill else "k", mew=0.6 if not fill else 0.3,
                        elinewidth=0.8, capsize=1.5, zorder=3)
    if curve is not None:
        ax.plot(10 ** curve[0], curve[1], "k--", lw=1, zorder=2)
    for v, lab in guides:
        ax.axhline(v, color="0.6", lw=0.6, zorder=1)
        ax.annotate(lab, (0.98, v), xycoords=("axes fraction", "data"), xytext=(0, 1.5), textcoords="offset points",
                    fontsize=6.5, va="bottom", ha="right", color="0.35")
    if guides:
        lo, hi = ax.get_ylim()
        top = max(v for v, _ in guides)
        ax.set_ylim(lo, max(hi, top + 0.08 * (max(hi, top) - lo)))
    ax.set_xscale("log")


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.plots.ra_pr", description=__doc__.split("\n")[0])
    p.add_argument("--fit-pr-max", type=float, default=-1.5,
                   help="log10 Pr at or below which points set the prefactor of the GL Pe curve")
    p.add_argument("--no-gl", action="store_true", help="leave out the Grossmann-Lohse curves")
    p.add_argument("--include-running", action="store_true", help="also use points whose status is not 'finished'")
    p.add_argument("--results", type=Path, default=rc.RESULTS_CSV, help="results table (default: results.csv at the top of the run tree, rbc.cases.RESULTS_CSV)")
    p.add_argument("--out", type=Path, default=Path("figures"), help="output folder")
    p.add_argument("--png", action="store_true", help="also write PNG previews")
    p.add_argument("--no-tex", action="store_true", help="never use LaTeX for text (default: use it where it is installed)")
    return p


def main(argv=None) -> None:
    """Command-line entry point.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    from matplotlib.cm import ScalarMappable
    from matplotlib.lines import Line2D

    a = get_parser().parse_args(argv)
    style.use("paper", usetex=False if a.no_tex else None)
    df = rc.load_results(a.results)
    rc.require_columns(df, ["Nu"], "the Ra Pr figure")
    df = df[np.isfinite(df["Nu"]) & (df["Nu"] > 1)]
    if not a.include_running:
        df = df[df["status"] == "finished"]
    if df.empty:
        raise SystemExit("no points to draw")
    d = prepare(df)
    has_re = "Re" in d and d["Re"].notna().any()
    cmap, norm = colour_map(d["log_pr"])
    gl = None if a.no_gl else gl_limit(d["x"].min() - 0.2, d["x"].max() + 0.2)
    w, _ = style.figsize(1.0)
    fig, ax = plt.subplots(2, 2, figsize=(w, 0.85 * w), sharex=True, layout="constrained")

    compensated(ax[0, 0], d, "wT", cmap, norm, None if gl is None else (gl["x"], gl["nu1"] / 10 ** (0.5 * gl["x"])),
                r"no free parameter")
    ax[0, 0].set_ylabel(r"$(Nu-1)/(Ra\,Pr)^{1/2} = \langle wT\rangle$")
    exponents(ax[1, 0], d, "Nu", lambda v: v - 1, 0.0, cmap, norm, None if gl is None else (gl["x"], gl["s_nu1"]),
              [(0.2, r"1/5 (II$_l$)"), (0.5, r"1/2 (IV$_l$)")])
    ax[1, 0].set_ylabel(r"local exponent of $Nu-1$")

    if has_re:
        d_re = d[np.isfinite(d["Re"])]
        curve, lab = None, ""
        if gl is not None:
            fit = d_re[d_re["log_pr"] <= a.fit_pr_max + 1e-9]
            if len(fit):
                pe_gl = 10 ** np.interp(fit["x"], gl["x"], np.log10(gl["pe"]))
                amp = 10 ** float(np.mean(np.log10(fit["Pe"].to_numpy(float) / pe_gl)))
                curve = (gl["x"], amp * gl["pe"] / 10 ** (0.5 * gl["x"]))
                lab = rf"GL shape $\times{amp:.3g}$, fitted at $Pr \leq {style.pow10(a.fit_pr_max)}$"
                print(f"GL Pe prefactor fitted to {len(fit)} points: x {amp:.4g}")
        compensated(ax[0, 1], d_re, "urms", cmap, norm, curve, lab)
        exponents(ax[1, 1], d_re, "Re", lambda v: v, 1.0, cmap, norm, None if gl is None else (gl["x"], gl["s_pe"]),
                  [(0.4, r"2/5 (II$_l$)"), (0.5, r"1/2 (IV$_l$)")])
    else:
        for a_ in ax[:, 1]:
            a_.text(0.5, 0.5, "no Re in the results", transform=a_.transAxes, ha="center", va="center", color="0.5")
    ax[0, 1].set_ylabel(r"$Re\,Pr/(Ra\,Pr)^{1/2} = u_{\rm rms}/U_f$")
    ax[1, 1].set_ylabel(r"local exponent of $Pe = Re\,Pr$")
    for a_ in ax[1]:
        a_.set_xlabel(r"$Ra\,Pr$")
    keys = [Line2D([], [], ls="none", marker="o", color="0.4", mec="k", mew=0.3, ms=3.5),
            Line2D([], [], ls="none", marker="s", mfc="none", mec="0.4", ms=3.5)]
    labels = [r"Ra exponent ($\beta$, $\gamma_4$)", r"Pr exponent ($\alpha$, $\gamma_3+1$)"]
    if gl is not None:
        keys.append(Line2D([], [], color="k", ls="--", lw=1))
        labels.append(r"GL, $Pr\to0$ at fixed $Ra\,Pr$")
    fig.legend(keys, labels, loc="outside upper center", ncol=3, fontsize=6.5)
    sm = ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax, location="right", shrink=0.85)
    ticks = np.unique(d["log_pr"])
    cb.set_ticks(ticks, labels=[rf"${style.pow10(v)}$" for v in ticks])
    cb.set_label(r"$Pr$ (of the point, or of the secant's midpoint)", fontsize=8)
    print(style.save(fig, a.out / "ra_pr", png=a.png))


if __name__ == "__main__":
    main()
