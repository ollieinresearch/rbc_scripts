"""How Nu - 1 (or Re Pr) grows with Ra and decays with Pr, with the local exponents of both.

Two figures, each with four panels::

    Q / Q(Ra_ref) against Ra, one curve per Pr  |  Q / Q(Pr = 1) against Pr, one curve per Ra
    local Ra exponent of Q against Ra           |  local Pr exponent of Q against Pr

``--q Nu-1`` (default): Q = Nu - 1, exponents beta (Ra) and alpha (Pr). The right column
is :mod:`rbc.plots.pr_decay`.

``--q Re``: Q = Re Pr = UH/kappa, the velocity measured against thermal diffusion. With
Re ~ Pr^gamma_3 Ra^gamma_4 (Shishkina & Lohse 2024 notation), Re Pr ~ Pr^(gamma_3 + 1)
Ra^gamma_4, so the panels show gamma_4 and gamma_3 + 1. In IV_l both Nu and Re Pr go as
Pr^(1/2) Ra^(1/2), so the two figures can be compared panel by panel. On a fixed-Pr curve
the factor Pr cancels in the ratio, so the left column is the same as it would be for Re.

Left column. Each fixed-Pr curve is divided by its value at Ra_ref, by default the
smallest Ra of any plotted curve (``--ref-ra`` sets it, log10), so every curve starts at 1
on the left edge. A Pr without a run at Ra_ref is left out of the column and listed, never
extrapolated. For display only, the curve is also divided by (Ra / Ra_ref)^c
(``--ra-comp c``; default 1/3 for Nu - 1, where the high-Ra data settle, and 0 for Re Pr)::

    plotted = [Q / Q(Ra_ref)] (Ra / Ra_ref)^(-c),   slope = beta - c

so a flat curve sits on the c guide below it. The bottom panel shows beta (or gamma_4)
itself, not beta - c.

Each local exponent is a two-point secant between neighbouring runs, drawn at their
geometric midpoint.

Guides: the low-Pr regimes of Grossmann & Lohse (2000, 2001), I_l (Nu ~ Ra^1/4 Pr^1/8,
Re ~ Ra^1/2 Pr^-3/4), II_l (Ra^1/5 Pr^1/5, Ra^2/5 Pr^-3/5) and IV_l (Ra^1/2 Pr^1/2,
Ra^1/2 Pr^-1/2), and an unlabelled 1/3 on both Nu panels. For Re Pr the Pr guides are the
Re exponents plus 1 (1/4, 2/5, 1/2). ``--compensated`` (Nu - 1 only) adds the local Ra
exponent of the Shishkina & Lohse low-Pr prediction Nu ~ Pr^(1/2) Ra^(1/2) / (log Ra)^2::

    ln Nu = (1/2) ln Ra - 2 ln(ln Ra) + const  =>  d ln Nu / d ln Ra = 1/2 - 2 / ln Ra

(0.326 at Ra = 1e5, 0.376 at 1e7, 0.403 at 1e9). SL drop the Pr dependence inside the
logarithm, so the alpha guides do not change. Usage::

    python -m rbc.plots.growth_decay
    python -m rbc.plots.growth_decay --compensated
    python -m rbc.plots.growth_decay --q Re

Error bars: ±1 standard error, and with ``--errorbars all`` a whisker adding the
worst-case systematic bound from ``Nu_sys`` (none for Re; :mod:`rbc.plots.common`).
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rbc import cases as rc
from rbc import style
from rbc.plots.common import add_errorbar_arg, decade_ticks, errorbar, plain_log_y, sys_values

LN10 = np.log(10.0)
#: Column of the parameter varied along a curve, and of the one fixed on it.
AXES = {"ra": ("log_ra", "log_pr"), "pr": ("log_pr", "log_ra")}
#: Per quantity: results column, offset subtracted, TeX, power of Pr in Q, exponent
#: symbols along Ra and Pr, and the default Ra compensation.
QUANTITIES = {
    "Nu-1": dict(col="Nu", sub=1.0, tex="Nu-1", pr_pow=0, sym={"ra": r"\beta", "pr": r"\alpha"}, comp=1 / 3),
    "Re": dict(col="Re", sub=0.0, tex=r"Re\,Pr", pr_pow=1, sym={"ra": r"\gamma_4", "pr": r"\gamma_3 + 1"}, comp=0.0),
}
#: Guide exponents (of Q) and their labels; an empty label draws the number alone.
GUIDES = {
    ("Nu-1", "ra"): {1 / 4: r"I$_l$", 1 / 5: r"II$_l$", 1 / 2: r"IV$_l$", 1 / 3: ""},
    ("Nu-1", "pr"): {1 / 8: r"I$_l$", 1 / 5: r"II$_l$", 1 / 2: r"IV$_l$", 1 / 3: ""},
    ("Re", "ra"): {1 / 2: r"I$_l$, IV$_l$", 2 / 5: r"II$_l$"},
    ("Re", "pr"): {1 / 4: r"I$_l$", 2 / 5: r"II$_l$", 1 / 2: r"IV$_l$"},
}


def frac(v: float) -> str:
    """A number as a simple fraction where it is one (0.5 -> ``1/2``), else to 3 figures.

    Parameters
    ----------
    v : float

    Returns
    -------
    str
    """
    f = Fraction(v).limit_denominator(60)
    if abs(float(f) - v) > 1e-3:
        return f"{v:.3g}"
    return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def paren(tex: str) -> str:
    """Wrap a TeX expression in parentheses (brackets if it has some) unless it is one symbol.

    Parameters
    ----------
    tex : str

    Returns
    -------
    str
    """
    if "(" in tex:
        return f"[{tex}]"
    return f"({tex})" if any(c in tex for c in "-,") else tex


def sl_beta(ra):
    """Local Ra exponent of the Shishkina & Lohse low-Pr law, 1/2 - 2 / ln Ra.

    Parameters
    ----------
    ra : array_like
        Rayleigh numbers.

    Returns
    -------
    numpy.ndarray
    """
    return 0.5 - 2.0 / np.log(np.asarray(ra, float))


def auto_ref(df, along, min_points=2):
    """The smallest value of the varied parameter on any curve.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows.
    along : {"ra", "pr"}
        Parameter varied along each curve.
    min_points : int, optional
        Fewest points for a curve to count.

    Returns
    -------
    float
        log10 of the reference value. :func:`curves` lists the curves without a run there.
    """
    a, o = AXES[along]
    lows = [g[a].min() for _, g in df.groupby(o) if g[a].nunique() >= min_points]
    if not lows:
        raise SystemExit("no curve has enough points")
    return float(min(lows))


def curves(df, q, along, ref, comp=0.0, min_points=2):
    """Normalized curves and local exponents along one parameter.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows (``log_ra``, ``log_pr``, the quantity's column and, optionally, its
        ``_se``).
    q : {"Nu-1", "Re"}
        Quantity (``"Re"`` plots Re Pr).
    along : {"ra", "pr"}
        Parameter X varied along each curve (the other one labels the curve).
    ref : float
        log10 of the X each curve is divided by its value at.
    comp : float, optional
        Display compensation c: the ratio is multiplied by (X / X_ref)^(-c). It changes
        the curves, not the exponents.
    min_points : int, optional
        Fewest points for a curve.

    Returns
    -------
    rows : list of dict
        Per curve: ``label`` (log10 of the fixed parameter), ``X``, ratio ``r``, its error
        ``sr`` (None if unknown) and systematic bound ``br``, and the secants ``X_mid``,
        ``slope`` (local exponent of Q), ``slope_err`` (None if unknown), ``slope_sys``.
        Relative errors of independent runs add in quadrature; systematic bounds add
        linearly (worst case, :mod:`rbc.analysis.exponents`). The powers of Pr and Ra are
        exact and change no relative error.
    skipped : list of float
        Labels of curves without a run at the reference value.
    """
    spec = QUANTITIES[q]
    pow_x = spec["pr_pow"] if along == "pr" else 0
    a, o = AXES[along]
    rows, skipped = [], []
    for lab, g in df.groupby(o):
        g = g.sort_values(a)
        if g[a].nunique() < min_points:
            continue
        isref = np.isclose(g[a], ref)
        if not isref.any():
            skipped.append(float(lab))
            continue
        lx = g[a].to_numpy(float)
        v = g[spec["col"]].to_numpy(float) - spec["sub"]
        e = g[f"{spec['col']}_se"].to_numpy(float) if f"{spec['col']}_se" in g else None
        rel = e / v if e is not None and np.all(np.isfinite(e)) else None
        brel = sys_values(g, q) / v
        r = v / v[isref][0] * 10 ** ((pow_x - comp) * (lx - ref))
        sr = None if rel is None else np.where(isref, 0.0, r * np.sqrt(rel ** 2 + rel[isref][0] ** 2))
        br = np.where(isref, 0.0, r * (brel + brel[isref][0]))
        dx = np.diff(lx)
        rows.append(dict(label=float(lab), X=10 ** lx, r=r, sr=sr, br=br, X_mid=10 ** (0.5 * (lx[1:] + lx[:-1])),
                         slope=np.diff(np.log10(v)) / dx + pow_x,
                         slope_err=None if rel is None else np.sqrt(rel[1:] ** 2 + rel[:-1] ** 2) / (LN10 * dx),
                         slope_sys=(brel[1:] + brel[:-1]) / (LN10 * dx)))
    return rows, skipped


def guides(ax, marks, sl=False):
    """Dashed guide lines, labelled at the right edge, and optionally the SL curve.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Exponent axes (x: Ra or Pr).
    marks : dict
        Exponent -> label (empty: the number alone).
    sl : bool, optional
        Also draw the local Ra exponent of Shishkina & Lohse with its log factor
        (:func:`sl_beta`); x must be Ra.
    """
    vals = list(marks)
    for g, name in marks.items():
        ax.axhline(g, color="0.5", lw=0.7, ls="--", zorder=0)
        ax.annotate(f"${frac(g)}$" + (f" ({name})" if name else ""), (0.99, g), xycoords=("axes fraction", "data"),
                    xytext=(0, 1.5), textcoords="offset points", ha="right", va="bottom", fontsize=6, color="0.35")
    if sl:
        xlim = ax.get_xlim()
        ra = np.logspace(*np.log10(xlim), 200)
        b = sl_beta(ra)
        ax.plot(ra, b, color="0.3", lw=0.9, ls="-.", zorder=0)
        ax.annotate(r"SL, $1/2 - 2/\ln Ra$", (0.99, b[-1]), xycoords=("axes fraction", "data"), xytext=(0, 1.5),
                    textcoords="offset points", ha="right", va="bottom", fontsize=6, color="0.3")
        ax.set_xlim(xlim)
        vals += [b.min(), b.max()]
    lo, hi = ax.get_ylim()
    lo, hi = min(lo, *vals), max(hi, *vals)
    ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.12 * (hi - lo))


def column(ax, axl, rows, q, along, ref, comp, sl=False, bars="all"):
    """Draw one column: the normalized curves (``ax``) and their local exponents (``axl``).

    Parameters
    ----------
    ax, axl : matplotlib.axes.Axes
        Top and bottom axes.
    rows : list of dict
        From :func:`curves`.
    q : {"Nu-1", "Re"}
        Quantity.
    along : {"ra", "pr"}
        Parameter on the x axis.
    ref : float
        log10 of the reference value.
    comp : float
        Display compensation c (see :func:`curves`).
    sl : bool, optional
        Draw the Shishkina & Lohse log-corrected exponent (Ra column only).
    bars : {"all", "stat", "none"}, optional
        Error bars drawn.
    """
    xname, lname = ("Ra", "Pr") if along == "ra" else ("Pr", "Ra")
    for r in rows:
        kw = style.category_kw(r["label"], lname.lower())
        errorbar(ax, r["X"], r["r"], r["sr"], r["br"], bars, ms=3, lw=0.9, capsize=1.5,
                 label=rf"${lname}={style.pow10(r['label'])}$", **kw)
        errorbar(axl, r["X_mid"], r["slope"], r["slope_err"], r["slope_sys"], bars, ms=3, lw=0.9, capsize=1.5, **kw)
    qt = QUANTITIES[q]["tex"]
    qc = rf"{paren(qt)}\,{xname}^{{-{frac(comp)}}}" if comp else qt
    ax.axhline(1, color="0.6", lw=0.6, ls=":")
    ax.axvline(10 ** ref, color="0.6", lw=0.6, ls=":")
    ax.set_yscale("log")
    plain_log_y(ax)
    ax.set_ylabel(rf"${paren(qc)}\,/\,{paren(qc)}_{{{xname}={style.pow10(ref)}}}$", fontsize=8)
    ax.legend(fontsize=6, loc="best", ncol=2 if len(rows) > 5 else 1, handlelength=1.5, columnspacing=0.8)
    for a in (ax, axl):
        a.set_xscale("log")
        decade_ticks(a, "x")
    guides(axl, GUIDES[(q, along)], sl)
    axl.set_ylabel(rf"local ${QUANTITIES[q]['sym'][along]} = d\log{paren(qt)}/d\log {xname}$", fontsize=8)
    axl.set_xlabel(style.SYM[xname])


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.plots.growth_decay", description=__doc__.split("\n")[0])
    p.add_argument("--q", choices=tuple(QUANTITIES), default="Nu-1", help="Nu-1, or Re (plotted as Re Pr)")
    p.add_argument("--ref-ra", type=float, help="log10 of the Ra each fixed-Pr curve is divided by its value at "
                                                "(default: the smallest Ra of any plotted Pr)")
    p.add_argument("--ref-pr", type=float, default=0.0, help="log10 of the Pr each fixed-Ra curve is divided by its value at")
    p.add_argument("--ra-comp", type=float, help="display compensation c of the Ra column, (Ra/Ra_ref)^-c "
                                                 "(default: 1/3 for Nu-1, 0 for Re)")
    p.add_argument("--compensated", action="store_true",
                   help="add the Shishkina-Lohse Ra exponent with its (log Ra)^-2 factor, 1/2 - 2/ln Ra (Nu-1 only)")
    p.add_argument("--min-points", type=int, default=2, help="fewest points for a curve")
    p.add_argument("--include-running", action="store_true", help="also use points whose status is not 'finished'")
    p.add_argument("--results", type=Path, default=rc.RESULTS_CSV, help="results table (default: results.csv at the top of the run tree, rbc.cases.RESULTS_CSV)")
    p.add_argument("--out", type=Path, default=Path("figures"), help="output folder")
    p.add_argument("--png", action="store_true", help="also write PNG previews")
    p.add_argument("--no-tex", action="store_true", help="never use LaTeX for text (default: use it where it is installed)")
    add_errorbar_arg(p)
    return p


def main(argv=None) -> None:
    """Command-line entry point.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    if a.compensated and a.q != "Nu-1":
        raise SystemExit("--compensated is only defined for Nu-1 (the log factor of SL's Re law is not implemented)")
    style.use("paper", usetex=False if a.no_tex else None)
    col = QUANTITIES[a.q]["col"]
    comp = QUANTITIES[a.q]["comp"] if a.ra_comp is None else a.ra_comp
    df = rc.load_results(a.results)
    rc.require_columns(df, [col], "the growth/decay figure")
    df = df[np.isfinite(df[col])]
    if not a.include_running:
        df = df[df["status"] == "finished"]
    ref_ra = a.ref_ra if a.ref_ra is not None else auto_ref(df, "ra", a.min_points)
    cols = {}
    for along, ref, c in (("ra", ref_ra, comp), ("pr", a.ref_pr, 0.0)):
        rows, skipped = curves(df, a.q, along, ref, c, a.min_points)
        if skipped:
            print(f"no run at {'Ra' if along == 'ra' else 'Pr'} = 1e{ref:g} for {'Pr' if along == 'ra' else 'Ra'} = "
                  + ", ".join(f"1e{s:g}" for s in skipped) + "; left out of that column")
        if not rows:
            raise SystemExit(f"no curve along {along} has a run at 1e{ref:g}")
        cols[along] = (rows, ref, c)
    w, _ = style.figsize(1.0)
    fig, axes = plt.subplots(2, 2, figsize=(w, 0.95 * w), sharex="col", layout="constrained", height_ratios=[1.3, 1])
    for j, along in enumerate(("ra", "pr")):
        rows, ref, c = cols[along]
        column(axes[0, j], axes[1, j], rows, a.q, along, ref, c, a.compensated and along == "ra", a.errorbars)
    tag = (f"growth_decay_{a.q.replace('-', 'm')}" + ("_compensated" if a.compensated else "")
           + (f"_c{comp:.3g}".replace(".", "p") if a.ra_comp is not None else "")
           + (f"_refra{a.ref_ra:g}".replace(".", "p") if a.ref_ra is not None else "")
           + (f"_refpr{a.ref_pr:g}".replace(".", "p") if a.ref_pr else ""))
    print(style.save(fig, a.out / tag, png=a.png))
    table = pd.DataFrame([dict(along=along, fixed_log=r["label"], X_mid=x, exponent=s,
                               err=np.nan if r["slope_err"] is None else r["slope_err"][i], sys=r["slope_sys"][i])
                          for along in cols for r in cols[along][0] for i, (x, s) in enumerate(zip(r["X_mid"], r["slope"]))])
    a.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(a.out / f"{tag}_local.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
