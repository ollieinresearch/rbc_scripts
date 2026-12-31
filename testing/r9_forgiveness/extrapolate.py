"""Task 5: apply the rules to (log Ra, log Pr) = (6, -4): is N_z = 256 or 288 needed?

Inputs at the target point: every run found in results.csv or in the run tree folder
(``ra1e6/pr1e-4/*``), read like the study runs. η needs Nu: the run with the longest
averaging that has a ``nusselt.json`` gives it; η ~ (Nu - 1)^(-1/4), so an error of x% in
Nu - 1 moves η by about x/4 %. δ_T and δ_u come from the same run's ``profiles.json``.

Rules (each gives the N_z needed for 1% in Nu - 1)
    H-A: for each field and direction that passes the tail checks at the target, the
    decades needed are D_1% (the q of candidate ``HA_<f>_<d>`` at N_1%, median and largest
    over the studies), and the target's measured width turns them into N_z:
    N_z = D_1% ln 10 / ln rho (vertical), N_z = D_1% ln 10 L_x / (2 pi d) (horizontal,
    N_x = 2 N_z). The binding one is the largest.
    Length scales: for each candidate of :mod:`.scales`, the N_z where q(N_z) equals the
    studies' median and largest q at N_1%.
    Margins at N_z = 256 and 288 are q(N_z) / q_1%.

What is extrapolated: D_1% or q_1% is assumed to carry over from the studies to the target.
The distance is reported as the Pr and Ra distance to the nearest study and whether the
target's q lies inside the studies' range.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from rbc import cases as rc
from . import common, data, scales, widths

CHOICES = (256, 288)


def find_runs(df: pd.DataFrame, root: Path, x: float, y: float) -> pd.DataFrame:
    """Runs at a point: results rows, plus folders in the run tree not in results.csv.

    Parameters
    ----------
    df : pandas.DataFrame
        All results rows.
    root : pathlib.Path
        Run tree.
    x, y : float
        log10 Ra, log10 Pr.

    Returns
    -------
    pandas.DataFrame
        ``log_ra``, ``log_pr``, ``label``, ``path``, ``in_results`` and the results columns.
    """
    g = df[(df["log_ra"] == x) & (df["log_pr"] == y)].copy()
    g["in_results"] = True
    folder = Path(root) / f"ra{rc.folder_value(x)}" / f"pr{rc.folder_value(y)}"
    extra = []
    if folder.is_dir():
        known = set(g["label"].astype(str))
        for d in sorted(p for p in folder.iterdir() if p.is_dir()):
            if d.name not in known and ((d / "spectra").is_dir() or (d / "snapshots").is_dir()):
                extra.append(dict(log_ra=x, log_pr=y, label=d.name, path=str(d), in_results=False))
    if extra:
        g = pd.concat([g, pd.DataFrame(extra)], ignore_index=True)
    return g.reset_index(drop=True)


def target_lengths(runs: pd.DataFrame, root: Path, x: float, y: float) -> tuple[dict, str]:
    """η, η_θ, δ_T, δ_u at the target from the run with the longest averaging.

    Parameters
    ----------
    runs : pandas.DataFrame
        :func:`find_runs`.
    root : pathlib.Path
        Run tree.
    x, y : float
        Point.

    Returns
    -------
    lengths : dict
        As :func:`.scales.lengths`, plus ``Nu``, ``Nu_se``, ``T_avg``, ``converged``.
    source : str
        Which run and files.
    """
    best, bestT = None, -1.0
    for _, r in runs.iterrows():
        d = data.run_dir(r, root)
        nu = data.read_json(d / "outputs" / "nusselt.json")
        if "Nu" in nu and nu.get("T_avg", 0) > bestT:
            best, bestT = (r, d, nu), nu.get("T_avg", 0)
    if best is None:
        return dict(eta=np.nan, etaT=np.nan, deltaT=np.nan, deltau=np.nan, mid=0.5, Nu=np.nan), "no nusselt.json"
    r, d, nu = best
    prof = data.read_json(d / "outputs" / "profiles.json")
    Ra, Pr = 10.0 ** x, 10.0 ** y
    eta = (Pr ** 2 / (Ra * (nu["Nu"] - 1))) ** 0.25
    row = dict(eta=eta, log_pr=y, delta_T=prof.get("delta_T", np.nan), delta_u_slope=prof.get("delta_u_slope", np.nan))
    ln = scales.lengths(row)
    ln.update(Nu=nu["Nu"], Nu_se=nu.get("Nu_se", np.nan), T_avg=nu.get("T_avg", np.nan),
              converged=bool(nu.get("converged_stat", False)))
    return ln, f"{r['label']} (T_avg {nu.get('T_avg', np.nan):.3g}, converged_stat {nu.get('converged_stat')})"


def solve_N(fun, target: float, lo: float = 8, hi: float = 8192) -> float:
    """Smallest N_z in [lo, hi] with fun(N) = target, for fun increasing (NaN if none)."""
    if not np.isfinite(target):
        return np.nan
    g = lambda n: float(fun(n)) - target
    try:
        if g(lo) >= 0:
            return lo
        if g(hi) < 0:
            return np.nan
        return float(brentq(g, lo, hi))
    except (ValueError, ZeroDivisionError):
        return np.nan


def run(ctx: dict, wres: dict, sres: dict, root: Path, x: float = 6.0, y: float = -4.0, plot: bool = True) -> dict:
    """Apply every rule at the target; write ``out/extrapolate.*``.

    Parameters
    ----------
    ctx : dict
        :func:`.data.run` result.
    wres : dict
        :func:`.widths.run` result.
    sres : dict
        :func:`.scales.run` result.
    root : pathlib.Path
        Run tree.
    x, y : float, optional
        Target point.
    plot : bool, optional
        Unused (kept for a uniform interface).

    Returns
    -------
    dict
        ``runs``, ``fits``, ``lengths``, ``rules`` (per rule: N needed and margins), ``distance``,
        ``exponents``.
    """
    tr = find_runs(ctx["df"], root, x, y)
    fits, excl = widths.fit_many(tr, root, "target runs") if len(tr) else (pd.DataFrame(), pd.DataFrame())
    ln, src = target_lengths(tr, root, x, y)
    summ = sres["summary"]
    Lx = float(fits["Lx"].iloc[0]) if len(fits) and "Lx" in fits else 2.0
    rules = []
    for c in scales.CANDIDATES:
        if c not in summ or not np.isfinite(summ[c].get("q_med", np.nan)):
            continue
        q_med, q_max = summ[c]["q_med"], summ[c]["q_max"]
        if c.startswith("HA_"):
            for _, f in fits.sort_values("Nz").iterrows():
                fn = lambda n, f=f: scales.measure(c, n, ln, f, float(f["Lx"]))
                if not np.isfinite(fn(256.0)):
                    continue
                rules.append(dict(rule=c, run=f["label"], s=summ[c]["s"], q_med=q_med, q_max=q_max,
                                  N_med=solve_N(fn, q_med), N_max=solve_N(fn, q_max),
                                  **{f"margin_{n}": float(fn(float(n))) / q_max for n in CHOICES},
                                  q_here_256=float(fn(256.0))))
        else:
            fn = lambda n: scales.measure(c, n, ln, None, Lx)
            if not np.isfinite(fn(256.0)):
                continue
            rules.append(dict(rule=c, run="lengths", s=summ[c]["s"], q_med=q_med, q_max=q_max,
                              N_med=solve_N(fn, q_med), N_max=solve_N(fn, q_max),
                              **{f"margin_{n}": float(fn(float(n))) / q_max for n in CHOICES},
                              q_here_256=float(fn(256.0))))
    rt = pd.DataFrame(rules)
    common.write_csv("extrapolate_rules", rt)
    if len(fits):
        common.write_csv("extrapolate_target_fits", fits)
    pts = [(s["log_ra"], s["log_pr"]) for s in ctx["studies"]]
    near = min(pts, key=lambda p: (abs(p[0] - x) + abs(p[1] - y), abs(p[1] - y))) if pts else None
    dist = dict(nearest=near, d_log_ra=(x - near[0]) if near else np.nan, d_log_pr=(y - near[1]) if near else np.nan,
                study_pr_range=(min(p[1] for p in pts), max(p[1] for p in pts)) if pts else None)
    ex = data.node_exponents(ctx["prod"], x, y)

    L = [f"R9 task 5: N_z needed at (log Ra, log Pr) = ({x:g}, {y:g}) (testing/r9_forgiveness/extrapolate.py)", "",
         f"Runs found: " + (", ".join(f"{r['label']}{'' if r['in_results'] else ' (not in results.csv)'}"
                                      for _, r in tr.iterrows()) or "none"),
         f"Lengths from {src}: η = {common.fmt(ln['eta'], '.4g')}, η_θ = {common.fmt(ln['etaT'], '.4g')}, "
         f"δ_T = {common.fmt(ln['deltaT'], '.4g')}, δ_u = {common.fmt(ln['deltau'], '.4g')}, Nu = {common.fmt(ln.get('Nu'), '.5g')}"]
    for _, f in fits.iterrows():
        L.append(f"  tail fits {f['label']} ({f['n_writes']} writes, t {f['t_first']:.3g}-{f['t_last']:.3g}, {f['t0_source']}): "
                 f"d_vel_h {common.fmt(f['vel_h'], '.4g')} [{f['vel_h_why'] or 'ok'}], d_temp_h {common.fmt(f['temp_h'], '.4g')} "
                 f"[{f['temp_h_why'] or 'ok'}], lnρ_vel {common.fmt(f['vel_z_rate'], '.4g')} [{f['vel_z_why'] or 'ok'}], "
                 f"lnρ_temp {common.fmt(f['temp_z_rate'], '.4g')} [{f['temp_z_why'] or 'ok'}]")
    for _, r in (excl.iterrows() if len(excl) else []):
        L.append(f"  unreadable {r['label']}: {r['reason']}")
    L += ["", "Rules, ordered by the studies' scatter s (best first). N_med / N_max: N_z giving the studies' median / "
              "largest q at N_1%. Margin = q(N_z) / largest q_1% (>= 1 meets the strictest study).",
          f"  {'rule':<15}{'from':<16}{'s':>7}{'N_med':>8}{'N_max':>8}{'margin 256':>12}{'margin 288':>12}"]
    if len(rt):
        for _, r in rt.sort_values("s").iterrows():
            L.append(f"  {r['rule']:<15}{str(r['run']):<16}{common.fmt(r['s'], '.3f'):>7}{common.fmt(r['N_med'], '.0f'):>8}"
                     f"{common.fmt(r['N_max'], '.0f'):>8}{common.fmt(r['margin_256'], '.2f'):>12}"
                     f"{common.fmt(r['margin_288'], '.2f'):>12}")
    best = sres.get("best")
    if best and len(rt) and best in set(rt["rule"]):
        b = rt[rt["rule"] == best]
        L += ["", f"Best-supported rule ({best}): N_z for the median study {common.fmt(b['N_med'].max(), '.0f')}, "
                  f"for the strictest {common.fmt(b['N_max'].max(), '.0f')}; margins at 256: "
                  f"{common.fmt(b['margin_256'].min(), '.2f')}, at 288: {common.fmt(b['margin_288'].min(), '.2f')}"]
    L += ["", f"Extrapolation: nearest study {near}, Δlog Ra = {common.fmt(dist['d_log_ra'], '+g')}, "
              f"Δlog Pr = {common.fmt(dist['d_log_pr'], '+g')}; studies span log Pr {dist['study_pr_range']}.",
          f"β - α at the target: cells ({ex['n_cells']} complete) {common.fmt(ex['bma_cell'], '.4f')}, direct "
          f"({ex['bma_direct_kind']}) {common.fmt(ex['bma_direct'], '.4f')}; all corners converged: {ex['all_converged']}"]
    common.write_text("extrapolate", L)
    common.write_json("extrapolate", dict(lengths=ln, lengths_source=src, rules=rules, distance=dist, exponents=ex,
                                          runs=tr[["label", "path", "in_results"]].to_dict("records")))
    return dict(runs=tr, fits=fits, lengths=ln, rules=rt, distance=dist, exponents=ex)
