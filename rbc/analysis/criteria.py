"""Resolution criteria from the resolution studies, applied to every run.

**Studies** are the points marked ``res_check = 1`` in ``cases.csv``; nothing else is a
study, however many resolutions a folder holds. At a study point the baseline runs
(no label suffix) with the timestepper and code version of the finest converged run
(``converged_stat``) form the study, whatever their CFL safety factor; the others are
listed as not used. Each coarser converged run is compared with the finest on Nu from
⟨wT⟩::

    delta = Nu - Nu_ref,   sigma = sqrt(se² + se_ref²),   bound = |delta| + 2 sigma

in percent of Nu_ref - 1, classed by :func:`rbc.analysis.variants.status` (``good``:
bound <= tol, an equivalence test). The study's **verified run** is the coarsest run that,
with every converged run between it and the reference, is ``good``; the study's value of
each measure is that run's. With no verified run the reference's value is used, marked
unverified. A designated point that cannot form a study is listed with the reason.

The **bar** of each measure (:data:`MEASURES`) is its largest value over the studies of
the same dimension, naming the study that sets it: a run at least as resolved as every
verified run, in every measure, passes. Each run gets ``crit_<measure>`` (its value over
the bar), ``crit_margin`` (the smallest), ``crit_limit`` (which measure), ``crit_pass``
(``crit_margin >= 1``; empty without measures) and the smallest grid meeting every bar at
its own Nu and delta_u: ``crit_nz_min`` (with ``crit_nz_by``, the measure that sets it) and
``crit_nx_min`` (:func:`min_grid`).

Flags
    ``all agree``: every coarser converged run is ``good`` or ``likely good``, so the
    coarsest run tried still agrees and the study's values may be stricter than needed.
    ``none agree``: every coarser run is ``likely bad`` or ``bad``, so the reference is
    unverified and its values only a lower bound on what is needed.
    ``needs longer averaging: <label>``: the chain of good runs stops at a run whose
    comparison is too noisy to decide (``likely good`` or ``likely bad``).

Exponent bias
    ``r_max`` is the largest bound (in % of Nu - 1) of the verified runs: a run that
    passes is assumed to be no worse. A secant over h decades with relative bias at most r
    at each end moves by at most 2r/(h ln 10): 0.87 r_max along a slice (h = 1) and
    1.74 r_max for a Pr secant (h = 1/2). Printed, not drawn.

Outputs: ``criteria.txt`` and ``criteria.json`` next to the results table, and
``outputs/criteria.txt`` in every run (:func:`run_text`), the overview for that run. Run by
:mod:`rbc.collect`, which also adds the columns to ``results.csv``. The post-processing
job rewrites the run's own ``outputs/criteria.txt`` against the bars in the last
``criteria.json`` (:func:`write_run`). Alone::

    python -m rbc.analysis.criteria [--results results.csv] [--tol 1] [--no-runs]
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from rbc import cases as rc
from rbc.analysis.variants import TOL_PCT, status

#: Measures tested: column -> label. Larger is better resolved for each.
MEASURES = {"n_delta_u_slope": "nodes in δ_u (slope)", "kmax_eta_h": "k_max η horizontal",
            "kmax_eta_z": "k_max η vertical"}
LN10 = np.log(10)
#: Largest grid searched by :func:`min_grid`.
N_MAX = 1 << 16


def box(run: Path) -> tuple[float, float]:
    """Horizontal box size of a run: LX, LY from ``params.conf``, else ``Gam<Lx>_<Ly>`` in the label.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    tuple of float
        ``(Lx, Ly)``; 2 for any value that is not known.
    """
    prm = rc.read_params(run)
    m = re.search(r"Gam(\d+(?:\.\d+)?)_(\d+(?:\.\d+)?)", Path(run).name)
    lab = (float(m.group(1)), float(m.group(2))) if m else (2.0, 2.0)
    return float(prm.get("LX", lab[0])), float(prm.get("LY", lab[1]))


def scales(dim: int, Ra: float, Pr: float, Nu: float, nz: int, nx: int, Lx: float, Ly: float) -> dict:
    """Dissipation scales against the grid, from Nu and the grid alone (no spectra).

    Parameters
    ----------
    dim : int
        2 or 3 (no y direction in 2D).
    Ra, Pr, Nu : float
        Parameters and Nusselt number.
    nz, nx : int
        Chebyshev and Fourier modes (N_y = N_x).
    Lx, Ly : float
        Box size.

    Returns
    -------
    dict
        ``eta``, ``eta_T``, ``kmax_eta_<d>`` and ``kmax_etaT_<d>`` (:func:`rbc.analysis.resolution.scale_tests`);
        empty if an input is missing.
    """
    from rbc.analysis import resolution

    if not all(np.isfinite(v) for v in (Ra, Pr, Nu, nz, nx)):
        return {}
    sp = resolution.grid_spacings(int(nx), int(nx), int(nz), Lx, Ly)
    out = resolution.scale_tests(Ra, Pr, Nu, sp)
    if dim == 2:
        out = {k: v for k, v in out.items() if not k.endswith("_y")}
    return out


def measures(df: pd.DataFrame) -> pd.DataFrame:
    """The measures of :data:`MEASURES` for every row.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows.

    Returns
    -------
    pandas.DataFrame
        One column per measure (NaN where the row lacks it); ``kmax_eta_h`` is the smaller
        of ``kmax_eta_x`` and ``kmax_eta_y``.
    """
    col = lambda k: pd.to_numeric(df[k], errors="coerce") if k in df else pd.Series(np.nan, index=df.index)
    return pd.DataFrame({"n_delta_u_slope": col("n_delta_u_slope"),
                         "kmax_eta_h": np.fmin(col("kmax_eta_x"), col("kmax_eta_y")),
                         "kmax_eta_z": col("kmax_eta_z")}, index=df.index)


def _smallest(ok) -> int | None:
    """Smallest N in [2, N_MAX] with ``ok(N)`` true, for ``ok`` monotone in N (None if none)."""
    lo, hi = 2, N_MAX
    if not ok(hi):
        return None
    while lo < hi:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if ok(mid) else (mid + 1, hi)
    return lo


def min_grid(r, bar: dict) -> dict:
    """The smallest grid meeting every bar at a run's own Nu and delta_u.

    N_x from k_max η = π η N_x / L >= bar (L the larger of L_x, L_y). N_z the larger of
    the smallest N whose largest Gauss–Chebyshev gap gives k_max η >= bar and the smallest
    whose node count inside delta_u (counted as in :mod:`rbc.analysis.profiles`) reaches
    the bar. Rounding up to a size the process mesh divides is left to :mod:`rbc.plan`.

    Parameters
    ----------
    r : dict or pandas.Series
        A results row (``eta``, ``delta_u_slope``, ``Lx``, ``Ly``, ``dim``).
    bar : dict
        measure -> ``{"value": ...}`` for the run's dimension.

    Returns
    -------
    dict
        ``crit_nz_min``, ``crit_nz_by`` and ``crit_nx_min`` (NaN or "" where no bar or no input).
    """
    from rbc.analysis.profiles import cheb_grid
    from rbc.spectra.core import chebyshev_grid

    num = lambda k: pd.to_numeric(r.get(k), errors="coerce")
    eta, du = num("eta"), num("delta_u_slope")
    b = {k: bar.get(k, {}).get("value", np.nan) for k in MEASURES}
    out = dict(crit_nz_min=np.nan, crit_nz_by="", crit_nx_min=np.nan)
    if np.isfinite(eta) and np.isfinite(b["kmax_eta_h"]):
        L = max(num("Lx") if np.isfinite(num("Lx")) else 2.0,
                (num("Ly") if np.isfinite(num("Ly")) else 2.0) if r.get("dim") != 2 else 0.0)
        out["crit_nx_min"] = float(np.ceil(b["kmax_eta_h"] * L / (np.pi * eta)))
    cand = {}
    if np.isfinite(eta) and np.isfinite(b["kmax_eta_z"]):
        cand["kmax_eta_z"] = _smallest(lambda n: np.pi * eta / np.max(np.diff(chebyshev_grid(n))) >= b["kmax_eta_z"])
    if np.isfinite(du) and np.isfinite(b["n_delta_u_slope"]):
        cand["n_delta_u_slope"] = _smallest(lambda n: np.sum(cheb_grid(n) + 0.5 < du) >= b["n_delta_u_slope"])
    cand = {k: v for k, v in cand.items() if v is not None}
    if cand:
        k = max(cand, key=cand.get)
        out.update(crit_nz_min=float(cand[k]), crit_nz_by=k)
    return out


def _grid(g: pd.DataFrame) -> pd.Series:
    """Total modes of each row (N_x defaulting to 2 N_z), for ordering runs."""
    nx = pd.to_numeric(g["nx"], errors="coerce").fillna(2 * g["nz"])
    return g["nz"] * nx ** (2 if (g["dim"] == 3).all() else 1)


def studies(df: pd.DataFrame, cases: pd.DataFrame, tol: float = TOL_PCT) -> tuple[list[dict], list[tuple]]:
    """The resolution studies at the points marked ``res_check`` in ``cases.csv``.

    Parameters
    ----------
    df : pandas.DataFrame
        All results rows (not just production).
    cases : pandas.DataFrame
        The registry (:func:`rbc.cases.load_cases`).
    tol : float, optional
        Tolerance in percent of Nu - 1.

    Returns
    -------
    studies : list of dict
        Per study: ``point`` (``"dim, log Ra, log Pr"``), ``dim``, ``log_ra``, ``log_pr``,
        ``ref``, ``runs`` (every baseline run, coarsest first, with ``label``, ``nz``,
        ``nx``, ``safety``, ``delta_pct``, ``sigma_pct``, ``bound_pct`` and ``status``:
        ``reference``, ``good`` / ``likely good`` / ``likely bad`` / ``bad``,
        ``unconverged`` or ``not used: ...``), ``verified`` (label or None), ``basis``
        (the run whose values are used), ``values`` (measure -> value), ``r_pct`` (bound
        of the verified run) and ``flags`` (list of str).
    unusable : list of tuple
        ``(point, reason)`` for designated points that give no study.
    """
    m = measures(df)
    dims = set(df["dim"].unique())
    variant = df["variant"].fillna("").astype(str) if "variant" in df else pd.Series("", index=df.index)
    out, unusable = [], []
    marked = cases[cases["res_check"].astype(bool) & cases["dim"].isin(dims)]
    for _, c in marked.sort_values(["dim", "log_ra", "log_pr"]).iterrows():
        dim, lra, lpr = c["dim"], c["log_ra"], c["log_pr"]
        point = f"{dim:g}, {lra:g}, {lpr:g}"
        g = df[(df["dim"] == dim) & (df["log_ra"] == lra) & (df["log_pr"] == lpr) & (variant == "")]
        if g.empty:
            unusable.append((point, "no baseline runs"))
            continue
        g = g.assign(grid=_grid(g)).sort_values(["grid", "label"])
        conv = g.apply(rc.is_converged, axis=1)
        if not conv.any():
            unusable.append((point, "no converged baseline run"))
            continue
        ref = g[conv].iloc[-1]
        same = (g["stepper"].map(str) == str(ref["stepper"])) & (g["code"].map(str) == str(ref["code"]))
        use = conv & same & (g["grid"] < ref["grid"])
        if not use.any():
            unusable.append((point, f"only one converged resolution of {ref['stepper']} {ref['code']} ({ref['label']})"))
            continue
        q1 = ref["Nu"] - 1
        runs = []
        for i, r in g.iterrows():
            e = dict(label=r["label"], nz=int(r["nz"]), nx=None if pd.isna(r["nx"]) else int(r["nx"]),
                     safety=None if pd.isna(r.get("cfl_safety")) else float(r["cfl_safety"]),
                     delta_pct=np.nan, sigma_pct=np.nan, bound_pct=np.nan)
            if i == ref.name:
                e["status"] = "reference"
            elif not same[i]:
                e["status"] = f"not used: {r['stepper']} {r['code']}"
            elif not conv[i]:
                e["status"] = "unconverged"
            elif not r["grid"] < ref["grid"]:
                e["status"] = "not used: not coarser than the reference"
            else:
                d = 100 * (r["Nu"] - ref["Nu"]) / q1
                s = 100 * float(np.hypot(r["Nu_se"], ref["Nu_se"])) / q1
                e.update(delta_pct=d, sigma_pct=s, bound_pct=abs(d) + 2 * s, status=status(d, s, tol))
            runs.append(e)
        coarser = [e for e in runs if e["status"] in ("good", "likely good", "likely bad", "bad")]
        verified, flags = None, []
        for e in reversed(coarser):
            if e["status"] != "good":
                if e["status"] in ("likely good", "likely bad"):
                    flags.append(f"needs longer averaging: {e['label']}")
                break
            verified = e
        sts = {e["status"] for e in coarser}
        if sts <= {"good", "likely good"}:
            flags.insert(0, "all agree")
        elif sts <= {"likely bad", "bad"}:
            flags.insert(0, "none agree")
        basis = verified["label"] if verified else ref["label"]
        bi = g.index[g["label"] == basis][0]
        out.append(dict(point=point, dim=int(dim), log_ra=float(lra), log_pr=float(lpr), ref=ref["label"], runs=runs,
                        verified=verified and verified["label"], basis=basis,
                        values={k: float(m.loc[bi, k]) for k in MEASURES},
                        r_pct=verified["bound_pct"] if verified else np.nan, flags=flags))
    return out, unusable


def bars(st: list[dict]) -> dict:
    """The bar of each measure, per dimension: its largest value over the studies.

    Parameters
    ----------
    st : list of dict
        Studies (:func:`studies`).

    Returns
    -------
    dict
        dim -> measure -> ``{"value": float, "set_by": point}`` (NaN and "" if no study has it).
    """
    out = {}
    for dim in sorted({s["dim"] for s in st}):
        out[dim] = {}
        for k in MEASURES:
            v = [(s["values"][k], s["point"]) for s in st if s["dim"] == dim and np.isfinite(s["values"][k])]
            out[dim][k] = dict(zip(("value", "set_by"), max(v))) if v else dict(value=np.nan, set_by="")
    return out


def apply(df: pd.DataFrame, b: dict) -> pd.DataFrame:
    """Each row's measures against the bars of its dimension, and its minimum grid.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows.
    b : dict
        Bars (:func:`bars`).

    Returns
    -------
    pandas.DataFrame
        Copy with ``crit_<measure>``, ``crit_margin``, ``crit_limit``, ``crit_pass``,
        ``crit_nz_min``, ``crit_nz_by`` and ``crit_nx_min``.
    """
    df = df.copy()
    m = measures(df)
    bar = lambda k: df["dim"].map(lambda d: b.get(d, {}).get(k, {}).get("value", np.nan)).astype(float)
    ratio = pd.DataFrame({f"crit_{k}": m[k] / bar(k) for k in MEASURES}, index=df.index)
    for c in ratio:
        df[c] = ratio[c]
    known = ratio.notna().any(axis=1)
    df["crit_margin"] = ratio.min(axis=1)
    df["crit_limit"] = ""
    df.loc[known, "crit_limit"] = ratio[known].idxmin(axis=1).str.removeprefix("crit_")
    df["crit_pass"] = pd.Series(pd.NA, index=df.index, dtype="boolean")
    df.loc[known, "crit_pass"] = df.loc[known, "crit_margin"] >= 1
    mg = pd.DataFrame([min_grid(r, b.get(r["dim"], {})) for _, r in df.iterrows()], index=df.index)
    for c in mg:
        df[c] = mg[c] if len(mg) else []
    return df


def exponent_bias(r_pct: float) -> dict:
    """Worst-case exponent bias from a relative bias of at most ``r_pct`` % at each point.

    Parameters
    ----------
    r_pct : float
        Relative bound, percent.

    Returns
    -------
    dict
        ``slice`` (secant over one decade, 2r/ln 10) and ``pr_secant`` (half a decade, 4r/ln 10).
    """
    r = r_pct / 100
    return dict(slice=2 * r / LN10, pr_secant=2 * r / (0.5 * LN10))


def _g(v, fmt=".3g") -> str:
    """A number for the text reports, ``-`` if missing."""
    try:
        return format(v, fmt) if v is not None and np.isfinite(v) else "-"
    except TypeError:
        return "-"


def _clean(v):
    """JSON-safe copy: NaN and inf as None, numpy scalars as Python numbers."""
    if isinstance(v, dict):
        return {str(k): _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, float) and not np.isfinite(v):
        return None
    return v


def report(df: pd.DataFrame, st: list[dict], unusable: list, b: dict, tol: float) -> tuple[str, dict]:
    """Text and JSON summary of the criteria.

    Parameters
    ----------
    df : pandas.DataFrame
        Output of :func:`apply`.
    st, unusable
        Outputs of :func:`studies`.
    b : dict
        Bars (:func:`bars`).
    tol : float
        Tolerance used, percent of Nu - 1.

    Returns
    -------
    text : str
    rec : dict
        Contents of ``criteria.json``.
    """
    r = [s["r_pct"] for s in st if np.isfinite(s["r_pct"])]
    r_max = max(r) if r else np.nan
    eb = exponent_bias(r_max)
    when = datetime.datetime.now().isoformat(timespec="minutes")
    L = [f"Resolution criteria, {when}", "",
         f"Studies (points with res_check = 1; Nu from <wT> against the finest converged run; good if "
         f"|delta| + 2 sigma <= {tol:g}% of Nu-1):"]
    for s in st:
        L.append(f"  ({s['point']})  reference {s['ref']}" + (f"  FLAG: {'; '.join(s['flags'])}" if s["flags"] else ""))
        for e in s["runs"]:
            L.append(f"    {e['label']:<26}safety {_g(e['safety'], '.3g'):<7}{e['status']:<13}"
                     + ("" if not np.isfinite(e["delta_pct"]) else
                        f"delta {e['delta_pct']:+8.3f}%  sigma {e['sigma_pct']:6.3f}%  bound {e['bound_pct']:6.3f}%"))
        L.append(f"    values from {s['basis']}" + ("" if s["verified"] else " (unverified: no coarser run is good)")
                 + ": " + ", ".join(f"{MEASURES[k]} {_g(v)}" for k, v in s["values"].items()))
    if not st:
        L.append("  none")
    if unusable:
        L += ["", "Designated but not usable:"] + [f"  ({p}): {why}" for p, why in unusable]
    L += ["", "Bars (largest value over the studies):"]
    for dim, bd in b.items():
        for k, v in bd.items():
            L.append(f"  {dim}D {MEASURES[k]:<22}{_g(v['value']):>8}" + (f"  set by ({v['set_by']})" if v["set_by"] else
                                                                      "  (no study has this measure)"))
    L += ["", f"r_max = {_g(r_max)}% of Nu-1 (largest bound of a verified run); worst-case exponent bias "
              f"{_g(eb['slice'], '.4f')} along a slice (one decade), {_g(eb['pr_secant'], '.4f')} for a Pr secant "
              "(half a decade)", ""]
    prod = df[df["production"].astype(bool)] if "production" in df else df
    L.append("Production runs (value / bar; studies met per measure; margin = smallest ratio; minimum grid):")
    for _, row in prod.sort_values(["dim", "log_ra", "log_pr"]).iterrows():
        parts = []
        mr = measures(row.to_frame().T).iloc[0]
        for k in MEASURES:
            same = [s for s in st if s["dim"] == row["dim"] and np.isfinite(s["values"][k])]
            met = sum(mr[k] >= s["values"][k] for s in same)
            parts.append(f"{k} {_g(row[f'crit_{k}'], '.2f')} ({met}/{len(same)})")
        verdict = "-" if pd.isna(row["crit_pass"]) else ("pass" if row["crit_pass"] else "FAIL")
        pt = f"({row['dim']:g}, {row['log_ra']:g}, {row['log_pr']:g})"
        L.append(f"  {pt:<16}{row['label']:<24}{verdict:<5}margin {_g(row['crit_margin'], '.2f')} "
                 f"({row['crit_limit'] or '-'}); N_z >= {_g(row['crit_nz_min'], '.0f')}, "
                 f"N_x >= {_g(row['crit_nx_min'], '.0f')}; " + ", ".join(parts))
    rec = _clean(dict(written=when, tol_pct=tol, r_max_pct=r_max, exponent_bias=eb, bars=b, studies=st,
                      unusable=[list(u) for u in unusable]))
    return "\n".join(L) + "\n", rec


def run_text(r, rec: dict | None) -> str:
    """The overview of one run against the criteria (``outputs/criteria.txt``).

    Parameters
    ----------
    r : dict or pandas.Series
        The run's results row; with ``production`` and ``Nu_sys`` when written by
        :mod:`rbc.collect`.
    rec : dict or None
        Contents of ``criteria.json`` (None if there is none yet).

    Returns
    -------
    str
    """
    get = lambda k: r.get(k) if hasattr(r, "get") else None
    pt = f"({get('dim'):g}, {get('log_ra'):g}, {get('log_pr'):g})"
    L = [f"Resolution criteria for {get('path') or get('label')}", f"Point {pt}; label {get('label')}"]
    if not rec:
        return "\n".join(L + ["", "No criteria.json yet: run rbc.collect (analyse.sh) to set the bars."]) + "\n"
    bar = rec["bars"].get(str(int(get("dim"))), {})
    L.append(f"Bars from criteria.json of {rec.get('written', '?')}; tolerance {rec['tol_pct']:g}% of Nu-1; "
             f"r_max {_g(rec.get('r_max_pct'))}%")
    L.append("")
    one = get("converged")
    one = None if one is None or pd.isna(one) else str(one).lower() == "true"
    conv = rc.is_converged(r)
    L.append(f"Converged (converged_stat): {'yes' if conv else 'no'}; thirds within 1%: "
             f"{'-' if one is None else ('yes' if one else 'no')}"
             + ("  FLAG: converged_stat passes but the 1% thirds check fails" if conv and one is False else ""))
    if get("production") is not None and not pd.isna(get("production")):
        L.append(f"Production run of its point: {'yes' if bool(get('production')) else 'no'}")
    for s in rec.get("studies", []):
        if (s["dim"], s["log_ra"], s["log_pr"]) == (get("dim"), get("log_ra"), get("log_pr")):
            e = next((e for e in s["runs"] if e["label"] == get("label")), None)
            L.append(f"Study point: reference {s['ref']}, values from {s['basis']}"
                     + ("" if s["verified"] else " (unverified)") + (f"; FLAG: {'; '.join(s['flags'])}" if s["flags"] else ""))
            if e:
                L.append(f"  this run: {e['status']}" + ("" if e.get("bound_pct") is None else
                         f", delta {e['delta_pct']:+.3f}%, bound {e['bound_pct']:.3f}% of Nu-1"))
    for p, why in rec.get("unusable", []):
        if p == f"{get('dim'):g}, {get('log_ra'):g}, {get('log_pr'):g}":
            L.append(f"Study point, not usable: {why}")
    L += ["", "Measure                   value      bar  ratio  bar set by"]
    mr = measures(pd.DataFrame([dict(r)])).iloc[0]
    ratios = {}
    for k in MEASURES:
        b = bar.get(k, {})
        bv = b.get("value")
        ratios[k] = mr[k] / bv if bv and np.isfinite(mr[k]) else np.nan
        L.append(f"  {MEASURES[k]:<22}{_g(mr[k]):>8} {_g(bv):>8} {_g(ratios[k], '.2f'):>6}  "
                 + (f"({b['set_by']})" if b.get("set_by") else "no study"))
    known = {k: v for k, v in ratios.items() if np.isfinite(v)}
    if known:
        lim = min(known, key=known.get)
        L.append(f"Verdict: {'pass' if known[lim] >= 1 else 'FAIL'}, margin {known[lim]:.2f} (limited by {lim})")
    else:
        L.append("Verdict: -, no measure available")
    mg = min_grid(r, {k: {"value": (bar.get(k, {}).get("value") or np.nan)} for k in MEASURES})
    L.append(f"Smallest grid meeting every bar at this run's Nu and δ_u: N_z >= {_g(mg['crit_nz_min'], '.0f')}"
             + (f" ({mg['crit_nz_by']})" if mg["crit_nz_by"] else "") + f", N_x >= {_g(mg['crit_nx_min'], '.0f')}"
             f"; this run N_z = {_g(pd.to_numeric(get('nz'), errors='coerce'), '.0f')}, "
             f"N_x = {_g(pd.to_numeric(get('nx'), errors='coerce'), '.0f')}")
    if get("Nu_sys") is not None:
        ns = pd.to_numeric(get("Nu_sys"), errors="coerce")
        q1 = pd.to_numeric(get("Nu"), errors="coerce") - 1
        L.append("Systematic bound (rbc.analysis.variants): " + (f"{ns:.4g} ({100 * ns / q1:.3f}% of Nu-1)"
                 if np.isfinite(ns) else "none measured at this point"))
    return "\n".join(L) + "\n"


def load_rec(root: Path) -> dict | None:
    """``criteria.json`` at the top of a run tree.

    Parameters
    ----------
    root : pathlib.Path
        Top of the run tree.

    Returns
    -------
    dict or None
    """
    p = Path(root) / "criteria.json"
    return json.loads(p.read_text()) if p.exists() else None


#: Start of the line of ``integrity.txt`` that points at ``outputs/criteria.txt``.
INTEGRITY_LINE = "Resolution criteria (outputs/criteria.txt): "


def verdict_line(text: str) -> str:
    """The verdict of a :func:`run_text`, without its ``Verdict:`` prefix."""
    v = next((ln for ln in text.splitlines() if ln.startswith("Verdict: ")), "Verdict: -, no criteria.json yet")
    return v.removeprefix("Verdict: ")


def sync_integrity(out: Path, verdict: str) -> None:
    """Put the criteria verdict on the last line of ``integrity.txt``, replacing an older one.

    Parameters
    ----------
    out : pathlib.Path
        The run's ``outputs/``.
    verdict : str
        From :func:`verdict_line`.
    """
    p = out / "integrity.txt"
    if not p.exists():
        return
    lines = [ln for ln in p.read_text().rstrip("\n").split("\n") if not ln.startswith(INTEGRITY_LINE)]
    while lines and not lines[-1].strip():
        lines.pop()
    p.write_text("\n".join(lines + ["", INTEGRITY_LINE + verdict]) + "\n")


def write_run(run: Path) -> str:
    """Rewrite one run's ``outputs/criteria.txt`` against the bars in the last ``criteria.json``
    (the post-processing job's step).

    Parameters
    ----------
    run : pathlib.Path
        Run directory (``<root>/ra*/pr*/<label>``).

    Returns
    -------
    str
        The verdict (:func:`verdict_line`), also put in ``integrity.txt``.
    """
    from rbc import collect

    run = Path(run)
    r = collect.row(run)
    text = run_text(r, load_rec(run.parents[2]))
    (run / "outputs" / "criteria.txt").write_text(text)
    v = verdict_line(text)
    sync_integrity(run / "outputs", v)
    return v


def run(df: pd.DataFrame, out_dir: Path, cases: pd.DataFrame, tol: float = TOL_PCT, runs: bool = True) -> pd.DataFrame:
    """Find the studies, set the bars, apply them and write the reports.

    Parameters
    ----------
    df : pandas.DataFrame
        All results rows.
    out_dir : pathlib.Path
        Folder for ``criteria.txt`` and ``criteria.json``.
    cases : pandas.DataFrame
        The registry.
    tol : float, optional
        Tolerance in percent of Nu - 1.
    runs : bool, optional
        Also write ``outputs/criteria.txt`` in every run (rows with ``path``).

    Returns
    -------
    pandas.DataFrame
        ``df`` with the columns of :func:`apply`.
    """
    st, unusable = studies(df, cases, tol)
    b = bars(st)
    df = apply(df, b)
    text, rec = report(df, st, unusable, b, tol)
    (out_dir / "criteria.txt").write_text(text)
    (out_dir / "criteria.json").write_text(json.dumps(rec, indent=1))
    if runs and "path" in df:
        for _, r in df.iterrows():
            o = Path(r["path"]) / "outputs"
            if o.is_dir():
                text = run_text(r, rec)
                (o / "criteria.txt").write_text(text)
                sync_integrity(o, verdict_line(text))
    flagged = [f"({s['point']}) {'; '.join(s['flags'])}" for s in st if s["flags"]]
    print(f"criteria: {len(st)} studies" + (f", {len(unusable)} not usable" if unusable else "")
          + (f"; flagged: {', '.join(flagged)}" if flagged else "")
          + f"; r_max = {_g(rec['r_max_pct'])}%; wrote {out_dir / 'criteria.txt'}")
    return df


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.analysis.criteria", description=__doc__.split("\n")[0])
    p.add_argument("--results", type=Path, default=rc.RESULTS_CSV, help="results table (default: rbc.cases.RESULTS_CSV)")
    p.add_argument("--cases", type=Path, default=rc.CASES_CSV, help="cases.csv (default: data/cases.csv)")
    p.add_argument("--tol", type=float, default=TOL_PCT, help="agreement tolerance in percent of Nu-1")
    p.add_argument("--no-runs", action="store_true", help="do not write outputs/criteria.txt in the runs")
    return p


def main(argv=None) -> None:
    """Command-line entry point: read the tables, write the reports.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    run(pd.read_csv(a.results), a.results.parent, rc.load_cases(a.cases), a.tol, not a.no_runs)
    print((a.results.parent / "criteria.txt").read_text())


if __name__ == "__main__":
    main()
