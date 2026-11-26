"""Local scaling exponents mapped over the (Ra, Pr) plane, in discrete bands.

Three panels: the local Ra exponent and the local Pr exponent of Q (``--q Nu-1``, default:
beta and alpha of Nu - 1; ``--q Re``: gamma_4 and gamma_3 of Re), and their difference.
Each exponent is a two-point secant between neighbouring production runs,

    beta = d log Q / d log Ra  (fixed Pr),   alpha = d log Q / d log Pr  (fixed Ra),

placed at the pair's midpoint in (log Ra, log Pr), the same secants as in
:mod:`rbc.plots.pr_decay`. A run itself has no exponent (a derivative needs two runs), so
runs are drawn as small crosses and the secants as dots. Between the dots the exponent is
interpolated linearly over a triangulation in (log Ra, log Pr) and filled in solid bands
``--step`` wide (default 0.05 for Nu - 1, 0.025 for Re). Triangles with an edge longer
than ``--max-edge`` grid steps (measured in the typical spacing of each axis) are left
blank, so the map never bridges a gap in the parameter grid; nothing is extrapolated past
the points.

The third panel is beta - alpha for Nu - 1 and gamma_4 - gamma_3 - 1 for Re: zero wherever
Nu - 1 (or Pe = Re Pr) is locally a function of Ra Pr alone, as in the Pr -> 0 limit of
Grossmann-Lohse theory (:mod:`rbc.plots.ra_pr`). It is evaluated where both exponents can
be centred on the same spot: at a run with neighbours on both sides along both axes
(centred secants between the neighbours, squares) and at the centre of each cell of four
runs (each exponent the mean of the cell's two secants, diamonds). Both are exact linear
combinations of log Q at the runs, so their standard errors (from ``<col>_se``) account
for shared runs; bands are symmetric about zero, and regions where the difference is
within twice its error of zero are hatched.

The bands show values, not errors: a band edge between two neighbouring values is as
uncertain as they are. Usage::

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
#: Default band width per quantity.
STEP = {"Nu-1": 0.05, "Re": 0.025}
#: Pr exponent the collapse in Ra Pr asks of each quantity: Q(Ra Pr) needs beta = alpha for
#: Nu - 1, and Pe = Re Pr (Ra Pr) needs gamma_4 = gamma_3 + 1.
SHIFT = {"Nu-1": 0.0, "Re": 1.0}
LN10 = np.log(10.0)


def logs(df, col, f) -> dict:
    """log10 Q and its standard error at every point.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per point (``log_ra``, ``log_pr``, ``col``, optionally ``<col>_se``).
    col : str
        Column.
    f : callable
        Transform of the column (Q = f(column)); its error is that of the column.

    Returns
    -------
    dict
        (log_ra, log_pr) -> (log10 Q, standard error of log10 Q or NaN); points with
        Q <= 0 are left out.
    """
    se = df[f"{col}_se"].to_numpy(float) if f"{col}_se" in df else np.full(len(df), np.nan)
    q = f(df[col].to_numpy(float))
    out = {}
    for lr, lp, v, e in zip(df["log_ra"].to_numpy(float), df["log_pr"].to_numpy(float), q, se):
        if np.isfinite(v) and v > 0:
            out[(round(lr, 6), round(lp, 6))] = (np.log10(v), e / (v * LN10))
    return out


def combine(L: dict, coef: dict) -> tuple[float, float]:
    """A linear combination of log10 Q at several points, with its standard error.

    Parameters
    ----------
    L : dict
        Output of :func:`logs`.
    coef : dict
        (log_ra, log_pr) -> coefficient; every key must be in ``L``.

    Returns
    -------
    tuple of float
        Value and standard error (the points' errors are independent, so they add in
        quadrature with the squared coefficients; a shared point enters once).
    """
    v = sum(c * L[k][0] for k, c in coef.items())
    e = np.sqrt(sum((c * L[k][1]) ** 2 for k, c in coef.items()))
    return float(v), float(e)


def neighbours(keys, along: str) -> list[tuple]:
    """Adjacent pairs of points along one axis, the other held fixed.

    Parameters
    ----------
    keys : iterable of tuple
        (log_ra, log_pr) of the points.
    along : {"ra", "pr"}
        Axis.

    Returns
    -------
    list of tuple
        ``(a, b)`` with b the next point after a along the axis.
    """
    i, j = (0, 1) if along == "ra" else (1, 0)
    rows = {}
    for k in keys:
        rows.setdefault(k[j], []).append(k)
    out = []
    for r in rows.values():
        r = sorted(r, key=lambda k: k[i])
        out += list(zip(r[:-1], r[1:]))
    return out


def secant(a, b, along: str) -> dict:
    """Coefficients of the two-point secant d log10 Q / d log10 X between a and b.

    Parameters
    ----------
    a, b : tuple
        (log_ra, log_pr) of the two points, adjacent along ``along``.
    along : {"ra", "pr"}

    Returns
    -------
    dict
        Coefficients for :func:`combine`.
    """
    i = 0 if along == "ra" else 1
    dx = b[i] - a[i]
    return {a: -1 / dx, b: 1 / dx}


def secants(df, col, f, along: str, errors: bool = False):
    """Two-point local exponents of f(col) along one axis, at the pairs' midpoints.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per point (``log_ra``, ``log_pr``, ``col``, optionally ``<col>_se``).
    col : str
        Column.
    f : callable
        Transform of the column (Q = f(column)).
    along : {"ra", "pr"}
        Axis of the derivative; the other is held fixed.
    errors : bool, optional
        Also return each exponent's standard error.

    Returns
    -------
    numpy.ndarray
        Rows ``(log_ra, log_pr, exponent)``, or ``(log_ra, log_pr, exponent, se)`` with
        ``errors``.
    """
    L = logs(df, col, f)
    out = []
    for a, b in neighbours(L, along):
        v, e = combine(L, secant(a, b, along))
        out.append((0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), v) + ((e,) if errors else ()))
    return np.array(out).reshape(-1, 4 if errors else 3)


def differences(df, col, f, shift: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Ra exponent minus (Pr exponent + shift), at run points and at cell centres.

    At a run with neighbours on both sides along both axes, both exponents are centred
    secants between those neighbours. At the centre of a cell of four runs, each is the
    mean of the cell's two secants along its axis. Both are exact linear combinations of
    log10 Q at the runs, so the error of the difference accounts for the runs the two
    exponents share.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per point.
    col : str
        Column.
    f : callable
        Transform of the column.
    shift : float, optional
        Added to the Pr exponent (1 for Re, comparing gamma_4 with gamma_3 + 1).

    Returns
    -------
    tuple of numpy.ndarray
        Run-point and cell-centre rows ``(log_ra, log_pr, difference, se)``.
    """
    L = logs(df, col, f)
    nxt = {ax: dict(neighbours(L, ax)) for ax in ("ra", "pr")}
    prv = {ax: {b: a for a, b in nxt[ax].items()} for ax in ("ra", "pr")}

    def add(c, d, w):
        for k, v in d.items():
            c[k] = c.get(k, 0.0) + w * v

    runs, cells = [], []
    for k in L:
        if all(k in prv[ax] and k in nxt[ax] for ax in ("ra", "pr")):
            c = {}
            add(c, secant(prv["ra"][k], nxt["ra"][k], "ra"), 1.0)
            add(c, secant(prv["pr"][k], nxt["pr"][k], "pr"), -1.0)
            v, e = combine(L, c)
            runs.append((k[0], k[1], v - shift, e))
        r, u = nxt["ra"].get(k), nxt["pr"].get(k)
        if r is None or u is None or nxt["ra"].get(u) != nxt["pr"].get(r) or nxt["ra"].get(u) is None:
            continue
        ru = nxt["ra"][u]
        c = {}
        add(c, secant(k, r, "ra"), 0.5)
        add(c, secant(u, ru, "ra"), 0.5)
        add(c, secant(k, u, "pr"), -0.5)
        add(c, secant(r, ru, "pr"), -0.5)
        v, e = combine(L, c)
        cells.append((0.5 * (k[0] + r[0]), 0.5 * (k[1] + u[1]), v - shift, e))
    return np.array(runs).reshape(-1, 4), np.array(cells).reshape(-1, 4)


def grid_steps(xy: np.ndarray) -> list[float]:
    """Typical spacing of each axis: the median nonzero gap between sorted unique coordinates.

    Parameters
    ----------
    xy : numpy.ndarray
        Rows ``(log_ra, log_pr, ...)``.

    Returns
    -------
    list of float
        Spacing in log Ra and in log Pr (1 where an axis has a single value).
    """
    step = []
    for k in (0, 1):
        d = np.diff(np.unique(np.round(xy[:, k], 6)))
        step.append(float(np.median(d)) if d.size else 1.0)
    return step


def triangulation(pts: np.ndarray, max_edge: float, step=None) -> mtri.Triangulation:
    """Delaunay triangulation in (log Ra, log Pr), without triangles that bridge gaps.

    Parameters
    ----------
    pts : numpy.ndarray
        Rows ``(log_ra, log_pr, ...)``.
    max_edge : float
        Longest edge kept, in units of the typical spacing of each axis.
    step : sequence of float, optional
        That spacing in log Ra and log Pr (default: :func:`grid_steps` of ``pts``; pass
        the runs' spacing when the points interleave, as at runs and cell centres).

    Returns
    -------
    matplotlib.tri.Triangulation
    """
    step = grid_steps(pts) if step is None else step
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
        cb = fig.colorbar(cs, ax=ax, ticks=levels[:: max(1, len(levels) // 10)], format=f"%.{decimals(step)}f")
        cb.set_label(rf"local ${sym}$ (bands of {step:g})", fontsize=8)
    ax.plot(pts[:, 0], pts[:, 1], "o", color="k", ms=2.2, zorder=4)
    if values:
        label(ax, pts)
    axes_setup(ax, runs)


def decimals(step: float) -> int:
    """Decimals needed to print every multiple of a band width (at least 2).

    Parameters
    ----------
    step : float

    Returns
    -------
    int
    """
    txt = f"{step:g}"
    return max(2, len(txt.split(".")[1]) if "." in txt else 0)


def label(ax, pts, fmt="{:.2f}"):
    """Write each point's value centred just above it.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    pts : numpy.ndarray
        Rows ``(log_ra, log_pr, value, ...)``.
    fmt : str, optional
        Format of the value.
    """
    for x, y, v in pts[:, :3]:
        ax.annotate(fmt.format(v + 0.0 if abs(v) >= 0.005 else 0.0), (x, y), xytext=(0, 2.5), textcoords="offset points", ha="center",
                    va="bottom", fontsize=5.5, zorder=5)


def axes_setup(ax, runs):
    """Decade ticks, limits padded past the runs, and axis labels.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    runs : pandas.DataFrame
        The points used.
    """
    ra = np.arange(np.floor(runs["log_ra"].min()), np.ceil(runs["log_ra"].max()) + 1)
    pr = np.arange(np.floor(runs["log_pr"].min()), np.ceil(runs["log_pr"].max()) + 1)
    ax.set_xticks(ra, [rf"${style.pow10(v)}$" for v in ra])
    ax.set_yticks(pr, [rf"${style.pow10(v)}$" for v in pr])
    ax.set_xlim(runs["log_ra"].min() - 0.3, runs["log_ra"].max() + 0.3)
    ax.set_ylim(runs["log_pr"].min() - 0.25, runs["log_pr"].max() + 0.25)
    ax.set_xlabel(style.SYM["Ra"])
    ax.set_ylabel(style.SYM["Pr"])


def diff_panel(fig, ax, runs_pts, cell_pts, runs, sym, step, max_edge, values):
    """Map of the Ra exponent minus the Pr exponent (plus the collapse shift).

    Parameters
    ----------
    fig : matplotlib.figure.Figure
    ax : matplotlib.axes.Axes
    runs_pts, cell_pts : numpy.ndarray
        Differences at run points and cell centres (:func:`differences`).
    runs : pandas.DataFrame
        The points used (crosses).
    sym : str
        TeX of the difference.
    step : float
        Band width; the bands are symmetric about 0.
    max_edge : float
        See :func:`triangulation`.
    values : bool
        Write each value next to its point.
    """
    ax.plot(runs["log_ra"], runs["log_pr"], "x", color="0.55", ms=3, mew=0.6, zorder=3)
    pts = np.vstack([runs_pts, cell_pts])
    if len(pts) >= 3 and not np.all(triangulation(pts, max_edge, grid_steps(
            runs[["log_ra", "log_pr"]].to_numpy(float))).mask):
        top = max(np.ceil(np.nanmax(np.abs(pts[:, 2])) / step) * step, step)
        levels = np.round(np.arange(-top, top + step / 2, step), 10) + 0.0
        tri = triangulation(pts, max_edge, grid_steps(runs[["log_ra", "log_pr"]].to_numpy(float)))
        cs = ax.tricontourf(tri, pts[:, 2], levels=levels, cmap="RdBu_r", zorder=1)
        ax.tricontour(tri, pts[:, 2], levels=levels, colors="k", linewidths=0.3, zorder=2)
        noise = (np.abs(pts[:, 2]) < 2 * pts[:, 3]).astype(float)
        if np.isfinite(pts[:, 3]).any() and noise.any():
            ax.tricontourf(tri, noise, levels=[0.5, 1.5], colors="none", hatches=["////"], zorder=2.5)
        cb = fig.colorbar(cs, ax=ax, ticks=levels[:: max(1, len(levels) // 10)], format=f"%.{decimals(step)}f")
        cb.set_label(rf"${sym}$ (bands of {step:g})", fontsize=8)
    for p_, mk, lab in ((runs_pts, "s", "at runs (centred)"), (cell_pts, "D", "at cell centres")):
        if len(p_):
            ax.plot(p_[:, 0], p_[:, 1], mk, color="k", ms=2.2, zorder=4, label=lab)
    if values:
        label(ax, pts)
    if len(pts):
        from matplotlib.patches import Patch
        h, lab = ax.get_legend_handles_labels()
        h.append(Patch(facecolor="none", edgecolor="0.3", hatch="////", lw=0.5))
        lab.append(r"within $2\sigma$ of 0")
        ax.legend(h, lab, fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, frameon=False,
                  handlelength=1.2, columnspacing=0.8)
    axes_setup(ax, runs)


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.plots.exponent_map", description=__doc__.split("\n")[0])
    p.add_argument("--q", choices=tuple(QUANTITIES), default="Nu-1", help="Nu-1 (beta, alpha) or Re (gamma_4, gamma_3)")
    p.add_argument("--step", type=float, default=None, help="width of the colour bands (default 0.05 for Nu-1, 0.025 for Re)")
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
    step = a.step or STEP[a.q]
    q = "Nu-1" if a.q == "Nu-1" else "Re"
    w, _ = style.figsize(1.0)
    fig, axes = plt.subplots(1, 3, figsize=(1.5 * w, 0.42 * w), layout="constrained")
    for ax, along, sym, name in zip(axes, ("ra", "pr"), syms, ("Ra", "Pr")):
        pts = secants(df, col, f, along)
        panel(fig, ax, pts, df, sym, step, a.max_edge, not a.no_values, a.cmap)
        ax.set_title(rf"${sym} = d\log({q})/d\log {name}$", fontsize=9)
    shift = SHIFT[a.q]
    dsym = rf"{syms[0]} - {syms[1]}" + (f" - {shift:g}" if shift else "")
    rp, cp = differences(df, col, f, shift)
    diff_panel(fig, axes[2], rp, cp, df, dsym, step, a.max_edge, not a.no_values)
    axes[2].set_title(rf"${dsym}$" + (r" (0: $Re\,Pr$ a function of $Ra\,Pr$)" if shift
                                       else r" (0: a function of $Ra\,Pr$)"), fontsize=9)
    tag = f"exponent_map_{a.q.replace('-', 'm')}"
    print(style.save(fig, a.out / tag, png=a.png))


if __name__ == "__main__":
    main()
