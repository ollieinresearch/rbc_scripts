"""Local scaling exponents mapped over the (Ra, Pr) plane, in bands of 0.05.

Two panels: the local Ra exponent and the local Pr exponent of Q (``--q Nu-1``, default:
beta and alpha of Nu - 1; ``--q Re``: gamma_4 and gamma_3 of Re). Each value is a two-point
secant between neighbouring production runs,

    beta = d log Q / d log Ra  (fixed Pr),   alpha = d log Q / d log Pr  (fixed Ra),

placed at the pair's midpoint in (log Ra, log Pr), the same secants as in
:mod:`rbc.plots.growth_decay` and :mod:`rbc.plots.pr_decay`. Between them the exponent is
interpolated linearly over a triangulation in (log Ra, log Pr) and filled in solid bands
``--step`` wide (default 0.05: 0.00-0.05, 0.05-0.10, ...). Triangles with an edge longer
than ``--max-edge`` grid steps (measured in the typical spacing of each axis) are left
blank, so the map never bridges a gap in the parameter grid; nothing is extrapolated past
the points. Each secant is marked with its value, each run with a small cross.

The bands show the secants' values, not their errors: a band edge between two neighbouring
secants is as uncertain as they are (see the local-exponent panels for error bars). Usage::

    python -m rbc.plots.exponent_map
    python -m rbc.plots.exponent_map --q Re
    python -m rbc.plots.exponent_map --step 0.1 --no-values
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from rbc import cases as rc
from rbc import style

#: Quantity -> (column, value transform, symbols of the Ra and Pr exponents).
QUANTITIES = {"Nu-1": ("Nu", lambda v: v - 1, (r"\beta", r"\alpha")),
              "Re": ("Re", lambda v: v, (r"\gamma_4", r"\gamma_3"))}


def secants(df, col, f, along: str):
    """Two-point local exponents of f(col) along one axis, at the pairs' midpoints.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per point (``log_ra``, ``log_pr``, ``col``).
    col : str
        Column.
    f : callable
        Transform of the column (Q = f(column)).
    along : {"ra", "pr"}
        Axis of the derivative; the other is held fixed.

    Returns
    -------
    numpy.ndarray
        Rows ``(log_ra, log_pr, exponent)``.
    """
    x, fixed = ("log_ra", "log_pr") if along == "ra" else ("log_pr", "log_ra")
    out = []
    for _, g in df.groupby(fixed):
        g = g.sort_values(x)
        q = f(g[col].to_numpy(float))
        xs = g[x].to_numpy(float)
        ok = np.isfinite(q) & (q > 0)
        q, xs = q[ok], xs[ok]
        for i in range(len(xs) - 1):
            e = np.log10(q[i + 1] / q[i]) / (xs[i + 1] - xs[i])
            mid = 0.5 * (xs[i] + xs[i + 1])
            other = g[fixed].iloc[0]
            out.append((mid, other, e) if along == "ra" else (other, mid, e))
    return np.array(out).reshape(-1, 3)


def triangulation(pts: np.ndarray, max_edge: float) -> mtri.Triangulation:
    """Delaunay triangulation in (log Ra, log Pr), without triangles that bridge gaps.

    Parameters
    ----------
    pts : numpy.ndarray
        Rows ``(log_ra, log_pr, value)``.
    max_edge : float
        Longest edge kept, in units of the typical spacing of each axis (the median of
        the nonzero gaps between sorted unique coordinates).

    Returns
    -------
    matplotlib.tri.Triangulation
    """
    step = []
    for k in (0, 1):
        u = np.unique(np.round(pts[:, k], 6))
        d = np.diff(u)
        step.append(np.median(d) if d.size else 1.0)
    tri = mtri.Triangulation(pts[:, 0], pts[:, 1])
    xs, ys = pts[:, 0] / step[0], pts[:, 1] / step[1]
    t = tri.triangles
    edge = np.max([np.hypot(xs[t[:, i]] - xs[t[:, j]], ys[t[:, i]] - ys[t[:, j]])
                   for i, j in ((0, 1), (1, 2), (2, 0))], axis=0)
    tri.set_mask(edge > max_edge)
    return tri


def panel(fig, ax, pts, runs, sym, step, max_edge, values, cmap):
    """One exponent map.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
    ax : matplotlib.axes.Axes
    pts : numpy.ndarray
        Secants (:func:`secants`).
    runs : pandas.DataFrame
        The points used (crosses).
    sym : str
        TeX symbol of the exponent.
    step : float
        Band width.
    max_edge : float
        See :func:`triangulation`.
    values : bool
        Write each secant's value next to it.
    cmap : str
        Colormap.
    """
    ax.plot(runs["log_ra"], runs["log_pr"], "x", color="0.55", ms=3, mew=0.6, zorder=3)
    if len(pts) >= 3:
        lo = np.floor(np.nanmin(pts[:, 2]) / step) * step
        hi = np.ceil(np.nanmax(pts[:, 2]) / step) * step
        levels = np.round(np.arange(lo, hi + step / 2, step), 10)
        if levels.size < 2:
            levels = np.array([lo, lo + step])
        tri = triangulation(pts, max_edge)
        cs = ax.tricontourf(tri, pts[:, 2], levels=levels, cmap=cmap, zorder=1)
        ax.tricontour(tri, pts[:, 2], levels=levels, colors="k", linewidths=0.3, zorder=2)
        cb = fig.colorbar(cs, ax=ax, ticks=levels[:: max(1, len(levels) // 10)], format="%.2f")
        cb.set_label(rf"local ${sym}$ (bands of {step:g})", fontsize=8)
    ax.plot(pts[:, 0], pts[:, 1], "o", color="k", ms=2.2, zorder=4)
    if values:
        for x, y, v in pts:
            right = x >= pts[:, 0].max() - 1e-9
            ax.annotate(f"{v:.2f}", (x, y), xytext=(-2 if right else 2, 2), textcoords="offset points",
                        ha="right" if right else "left", fontsize=5.5, zorder=5)
    ra = np.arange(np.floor(runs["log_ra"].min()), np.ceil(runs["log_ra"].max()) + 1)
    pr = np.arange(np.floor(runs["log_pr"].min()), np.ceil(runs["log_pr"].max()) + 1)
    ax.set_xticks(ra, [rf"${style.pow10(v)}$" for v in ra])
    ax.set_yticks(pr, [rf"${style.pow10(v)}$" for v in pr])
    ax.set_xlim(runs["log_ra"].min() - 0.3, runs["log_ra"].max() + 0.3)
    ax.set_ylim(runs["log_pr"].min() - 0.25, runs["log_pr"].max() + 0.25)
    ax.set_xlabel(style.SYM["Ra"])
    ax.set_ylabel(style.SYM["Pr"])


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.plots.exponent_map", description=__doc__.split("\n")[0])
    p.add_argument("--q", choices=tuple(QUANTITIES), default="Nu-1", help="Nu-1 (beta, alpha) or Re (gamma_4, gamma_3)")
    p.add_argument("--step", type=float, default=0.05, help="width of the colour bands")
    p.add_argument("--max-edge", type=float, default=1.5,
                   help="longest triangle edge kept, in grid steps (larger bridges gaps)")
    p.add_argument("--no-values", action="store_true", help="do not write the secant values")
    p.add_argument("--cmap", default="viridis", help="Matplotlib colormap")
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
    a = get_parser().parse_args(argv)
    style.use("paper", usetex=False if a.no_tex else None)
    col, f, syms = QUANTITIES[a.q]
    df = rc.load_results(a.results)
    rc.require_columns(df, [col], "the exponent map")
    df = df[np.isfinite(df[col])]
    if not a.include_running:
        df = df[df["status"] == "finished"]
    if df.empty:
        raise SystemExit("no points to map")
    w, _ = style.figsize(1.0)
    fig, axes = plt.subplots(1, 2, figsize=(w, 0.46 * w), layout="constrained")
    for ax, along, sym, name in zip(axes, ("ra", "pr"), syms, ("Ra", "Pr")):
        pts = secants(df, col, f, along)
        panel(fig, ax, pts, df, sym, a.step, a.max_edge, not a.no_values, a.cmap)
        ax.set_title(rf"${sym} = d\log({'Nu-1' if a.q == 'Nu-1' else 'Re'})/d\log {name}$", fontsize=9)
    tag = f"exponent_map_{a.q.replace('-', 'm')}"
    print(style.save(fig, a.out / tag, png=a.png))


if __name__ == "__main__":
    main()
