"""Inputs of the R9 test: the six resolution studies, Nu of both formulas, η, and exponents.

Studies
    :func:`rbc.analysis.criteria.studies` picks each study's reference (the finest
    converged baseline run) and classes every other run, so the reference matches the
    repository. Each run then gets Nu - 1 from ⟨wT⟩ and from ⟨|∇T|²⟩ with their batch-means
    standard errors and n_eff, from its own ``outputs/nusselt.json`` (results.csv has no
    standard error for ⟨|∇T|²⟩). Its error, for each formula, is::

        delta = 100 (Nu - Nu_ref) / (Nu_ref - 1),   sigma = 100 sqrt(se² + se_ref²) / (Nu_ref - 1)

    A run is ``used`` in the fits if the study classed it ``good``, ``likely good``,
    ``likely bad`` or ``bad`` (converged, same timestepper and code, coarser than the
    reference). Unconverged runs and those of another timestepper are kept in the tables,
    flagged, and never fitted. ``std_aspect`` is N_x = 2 N_z.

η check
    η = (Pr² / (Ra (Nu - 1)))^(1/4) from each row's Nu (⟨wT⟩), against results.csv's ``eta``.

Exponents at a grid node (x, y) = (log Ra, log Pr), of L = log10(Nu - 1), production runs
    ``cell``: the mean over the complete cells touching the node of the repository's cell
    estimator (:func:`rbc.analysis.exponents.cells`: β = mean of the two Ra-edge secants,
    α = mean of the two Pr-edge secants). Every estimate is a linear combination
    Σ g_i L_i of the corner values, so errors are sqrt(Σ g_i² sL_i²), with shared corners
    counted once.
    ``direct``: one secant along the m = 1 path Pr ∝ Ra^-1, which is the ν direction at
    fixed κ: β - α = [L(x+1, y-1) - L(x-1, y+1)] / 2 (centred), or the one-sided secant
    from the node when a neighbour is missing. β + α (the κ direction at fixed ν) is
    likewise [L(x+1, y+1) - L(x-1, y-1)] / 2. Within one cell, the diagonal secants equal
    β ± α/2 of the cell estimator identically; m = 1 spans two Pr steps, so these differ
    from the cell values by curvature terms, and the difference is reported.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from rbc import cases as rc
from rbc.analysis import criteria
from rbc.analysis import exponents as ex
from . import common

#: Study classes that are compared with the reference (rbc.analysis.criteria.CLASSES).
USED = set(criteria.CLASSES)
#: Formulas analysed: key in nusselt.json -> short name.
FORMULAS = {"avg_wT": "wT", "avg_grad_T_sq": "gT"}
#: Grid steps of the parameter grid, decades.
H_RA, K_PR = 1.0, 0.5


def run_dir(row, root: Path) -> Path:
    """Folder of a results row: its ``path`` if that exists, else under ``root``.

    Parameters
    ----------
    row : pandas.Series
        Results row (``path``, ``log_ra``, ``log_pr``, ``label``).
    root : pathlib.Path
        Run tree (``.../ollie_rb_data/3d``).

    Returns
    -------
    pathlib.Path
    """
    p = Path(str(row.get("path", "")))
    if str(row.get("path", "")) not in ("", "nan") and p.exists():
        return p
    return Path(root) / f"ra{rc.folder_value(row['log_ra'])}" / f"pr{rc.folder_value(row['log_pr'])}" / str(row["label"])


def read_json(p: Path) -> dict:
    """A JSON file as a dict ({} if missing or unreadable)."""
    try:
        return json.loads(Path(p).read_text())
    except (OSError, ValueError):
        return {}


def formula_stats(run: Path, row) -> dict:
    """Nu, standard error and n_eff of each formula of one run.

    Parameters
    ----------
    run : pathlib.Path
        Run folder.
    row : pandas.Series
        Its results row (fallback for ⟨wT⟩ when nusselt.json is missing).

    Returns
    -------
    dict
        ``Nu_<f>``, ``se_<f>``, ``neff_<f>`` for f in wT, gT; ``t0``, ``T_avg``; ``src``.
    """
    nu = read_json(run / "outputs" / "nusselt.json")
    out = dict(t0=nu.get("t0", np.nan), T_avg=nu.get("T_avg", row.get("T_avg", np.nan)),
               src="nusselt.json" if nu else "results.csv")
    for key, f in FORMULAS.items():
        s = nu.get(key, {})
        out[f"Nu_{f}"] = s.get("Nu", np.nan)
        out[f"se_{f}"] = s.get("se", np.nan)
        out[f"neff_{f}"] = s.get("n_eff", np.nan)
    if not nu:
        out.update(Nu_wT=row.get("Nu", np.nan), se_wT=row.get("Nu_se", np.nan), neff_wT=row.get("n_eff", np.nan),
                   Nu_gT=row.get("Nu_gradT", np.nan))
    return out


def load_results(path: Path) -> pd.DataFrame:
    """Every 3D row of results.csv (all runs, not only production).

    Parameters
    ----------
    path : pathlib.Path
        results.csv.

    Returns
    -------
    pandas.DataFrame
    """
    df = pd.read_csv(path)
    return df[df["dim"] == 3].reset_index(drop=True)


def eta_check(df: pd.DataFrame, tol_pct: float = 0.5) -> tuple[pd.DataFrame, dict]:
    """η recomputed from each row's Nu against the ``eta`` column.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows.
    tol_pct : float, optional
        Tolerance, percent.

    Returns
    -------
    table : pandas.DataFrame
        ``log_ra``, ``log_pr``, ``label``, ``eta``, ``eta_calc``, ``diff_pct``.
    summary : dict
        ``n``, ``n_fail``, ``max_abs_pct``, ``passed``.
    """
    Ra, Pr = 10.0 ** df["log_ra"], 10.0 ** df["log_pr"]
    calc = (Pr ** 2 / (Ra * (df["Nu"] - 1))) ** 0.25
    t = pd.DataFrame(dict(log_ra=df["log_ra"], log_pr=df["log_pr"], label=df["label"],
                          eta=df.get("eta", np.nan), eta_calc=calc))
    t["diff_pct"] = 100 * (t["eta_calc"] - t["eta"]) / t["eta"]
    ok = t["diff_pct"].abs() <= tol_pct
    have = t["diff_pct"].notna()
    return t, dict(n=int(have.sum()), n_fail=int((have & ~ok).sum()),
                   max_abs_pct=float(t["diff_pct"].abs().max()) if have.any() else np.nan,
                   passed=bool(have.any() and (ok | ~have).all()))


def study_runs(df: pd.DataFrame, cases: pd.DataFrame, root: Path) -> tuple[list[dict], list, pd.DataFrame]:
    """The six studies and one table row per run of each.

    Parameters
    ----------
    df : pandas.DataFrame
        All 3D results rows.
    cases : pandas.DataFrame
        cases.csv (:func:`rbc.cases.load_cases`).
    root : pathlib.Path
        Run tree.

    Returns
    -------
    studies : list of dict
        As :func:`rbc.analysis.criteria.studies`.
    unusable : list of tuple
        Designated points without a study, with the reason.
    runs : pandas.DataFrame
        Per run: identity, class, both formulas' Nu, se, n_eff, delta and sigma, the
        resolution columns of results.csv and the folder.
    """
    st, unusable = criteria.studies(df, cases, tol=1.0)
    rows = []
    for s in st:
        g = df[(df["log_ra"] == s["log_ra"]) & (df["log_pr"] == s["log_pr"])]
        by_label = {r["label"]: r for _, r in g.iterrows()}
        ref = by_label[s["ref"]]
        ref_dir = run_dir(ref, root)
        fs_ref = formula_stats(ref_dir, ref)
        for e in s["runs"]:
            r = by_label[e["label"]]
            d = run_dir(r, root)
            fs = fs_ref if e["label"] == s["ref"] else formula_stats(d, r)
            nz = int(e["nz"])
            nx = int(e["nx"]) if e["nx"] else 2 * nz
            row = dict(point=s["point"], log_ra=s["log_ra"], log_pr=s["log_pr"], label=e["label"], nz=nz, nx=nx,
                       std_aspect=nx == 2 * nz, status=e["status"], is_ref=e["label"] == s["ref"],
                       used=e["status"] in USED, converged=rc.is_converged(r), verified=e["label"] == s["verified"],
                       divider=e["label"] == s.get("divider"), path=str(d), **fs)
            for f in FORMULAS.values():
                q1 = fs_ref[f"Nu_{f}"] - 1
                row[f"delta_{f}"] = 100 * (fs[f"Nu_{f}"] - fs_ref[f"Nu_{f}"]) / q1
                row[f"sigma_{f}"] = 100 * float(np.hypot(fs[f"se_{f}"], fs_ref[f"se_{f}"])) / q1 \
                    if not row["is_ref"] else 100 * fs[f"se_{f}"] / q1
                row[f"Nu1_ref_{f}"] = q1
            for k in ("eta", "kmax_eta_x", "kmax_eta_y", "kmax_eta_z", "delta_T", "delta_u_slope", "vort_diff_pct",
                      "D_run", "D_run_at", "D_vel_x", "D_vel_y", "D_vel_z", "D_temp_x", "D_temp_y", "D_temp_z",
                      "Lx", "n_eff", "converged_stat"):
                row[k] = r.get(k, np.nan)
            row["neff_flag"] = bool(min(row.get("neff_wT", np.nan), row.get("neff_gT", np.nan)) < 50)
            rows.append(row)
    return st, unusable, pd.DataFrame(rows)


def _lookup(prod: pd.DataFrame) -> dict:
    """(x, y) -> (L, sL, converged) of the production runs, x and y rounded to half decades."""
    d = ex.prepare(prod)
    conv = {(round(float(a), 1), round(float(b), 1)): rc.is_converged(r)
            for a, b, (_, r) in zip(prod["log_ra"], prod["log_pr"], prod.iterrows())}
    return {(round(r.x, 1), round(r.y, 1)): (r.L, r.sL, conv.get((round(r.x, 1), round(r.y, 1)), False))
            for r in d.itertuples()}


def _combine(look: dict, weights: dict) -> tuple[float, float, list, bool]:
    """Value and error of Σ g_i L_i, the points used, and whether all were converged."""
    val = sum(g * look[p][0] for p, g in weights.items())
    err = np.sqrt(sum((g * look[p][1]) ** 2 for p, g in weights.items()))
    return float(val), float(err), sorted(weights), all(look[p][2] for p in weights)


def node_exponents(prod: pd.DataFrame, x: float, y: float) -> dict:
    """α, β, β - α and β + α at a grid node, by cells and by direct secants.

    Parameters
    ----------
    prod : pandas.DataFrame
        Production rows (one per point).
    x, y : float
        log10 Ra and log10 Pr of the node.

    Returns
    -------
    dict
        ``n_cells``; ``alpha_cell``, ``beta_cell``, ``bma_cell`` (β - α), ``bpa_cell`` (β + α),
        each with ``_err``; ``bma_direct``, ``bpa_direct`` with ``_err`` and ``_kind``
        (centred, forward, backward or none); ``bma_diff`` (direct - cell);
        ``all_converged`` (every point used passes converged_stat); ``points`` used.
    """
    look = _lookup(prod)
    x, y = round(float(x), 1), round(float(y), 1)
    h, k = H_RA, K_PR
    wb, wa, n = {}, {}, 0
    for x0 in (x - h, x):
        for y0 in (y - k, y):
            c = [(round(x0, 1), round(y0, 1)), (round(x0 + h, 1), round(y0, 1)),
                 (round(x0, 1), round(y0 + k, 1)), (round(x0 + h, 1), round(y0 + k, 1))]
            if not all(p in look for p in c):
                continue
            n += 1
            for p, gb, ga in zip(c, (-1, 1, -1, 1), (-1, -1, 1, 1)):
                wb[p] = wb.get(p, 0.0) + gb / (2 * h)
                wa[p] = wa.get(p, 0.0) + ga / (2 * k)
    out = dict(node=(x, y), n_cells=n)
    conv = []
    if n:
        wb = {p: g / n for p, g in wb.items()}
        wa = {p: g / n for p, g in wa.items()}
        for name, w in (("beta_cell", wb), ("alpha_cell", wa),
                        ("bma_cell", {p: wb.get(p, 0) - wa.get(p, 0) for p in set(wb) | set(wa)}),
                        ("bpa_cell", {p: wb.get(p, 0) + wa.get(p, 0) for p in set(wb) | set(wa)})):
            w = {p: g for p, g in w.items() if abs(g) > 1e-12}
            v, e, pts, c = _combine(look, w)
            out[name], out[f"{name}_err"] = v, e
            conv.append(c)
        out["points_cell"] = sorted(set(wb))
    else:
        for name in ("beta_cell", "alpha_cell", "bma_cell", "bpa_cell"):
            out[name], out[f"{name}_err"] = np.nan, np.nan
        out["points_cell"] = []
    for name, dy in (("bma_direct", -2 * k), ("bpa_direct", 2 * k)):
        fwd, bwd, me = (round(x + h, 1), round(y + dy, 1)), (round(x - h, 1), round(y - dy, 1)), (x, y)
        if fwd in look and bwd in look:
            w, kind = {fwd: 1 / (2 * h), bwd: -1 / (2 * h)}, "centred"
        elif fwd in look and me in look:
            w, kind = {fwd: 1 / h, me: -1 / h}, "forward"
        elif bwd in look and me in look:
            w, kind = {me: 1 / h, bwd: -1 / h}, "backward"
        else:
            out[name], out[f"{name}_err"], out[f"{name}_kind"] = np.nan, np.nan, "none"
            continue
        v, e, pts, c = _combine(look, w)
        out[name], out[f"{name}_err"], out[f"{name}_kind"] = v, e, kind
        out[f"{name}_points"] = pts
        conv.append(c)
    out["bma_diff"] = out["bma_direct"] - out["bma_cell"]
    out["all_converged"] = bool(conv) and all(conv)
    return out


def production(results: Path) -> pd.DataFrame:
    """Production rows of results.csv (3D), as the repository selects them.

    Parameters
    ----------
    results : pathlib.Path
        results.csv.

    Returns
    -------
    pandas.DataFrame
    """
    return rc.load_results(results, dim=3, production=True)


def run(results: Path, cases_path: Path, root: Path) -> dict:
    """Load everything, run the η check and the exponents, write ``out/data.*``.

    Parameters
    ----------
    results : pathlib.Path
        results.csv.
    cases_path : pathlib.Path
        cases.csv.
    root : pathlib.Path
        Run tree.

    Returns
    -------
    dict
        ``df`` (all rows), ``prod``, ``studies``, ``unusable``, ``runs``, ``exps`` (point ->
        :func:`node_exponents`), ``eta`` (check summary).
    """
    df = load_results(results)
    cases = rc.load_cases(cases_path, dim=3)
    prod = production(results)
    etab, eta = eta_check(df)
    st, unusable, runs = study_runs(df, cases, root)
    exps = {s["point"]: node_exponents(prod, s["log_ra"], s["log_pr"]) for s in st}

    common.write_csv("data_eta_check", etab)
    common.write_csv("data_runs", runs)
    L = ["R9 inputs (testing/r9_forgiveness/data.py)", "", f"results.csv: {results}", f"cases.csv:   {cases_path}",
         f"run tree:    {root}", "",
         f"η check (|η_calc/η - 1| <= 0.5%): {eta['n']} rows, {eta['n_fail']} fail, max |diff| "
         f"{common.fmt(eta['max_abs_pct'], '.3g')}%: {'PASS' if eta['passed'] else 'FAIL'}", "",
         f"Studies: {len(st)}" + (f"; not usable: {unusable}" if unusable else ""), ""]
    for s in st:
        L.append(f"  ({s['log_ra']:g}, {s['log_pr']:g})  reference {s['ref']}, verified {s['verified']}, "
                 f"dividing line {s.get('divider')}, flags: {'; '.join(s['flags']) or 'none'}")
        g = runs[runs["point"] == s["point"]].sort_values(["nz", "nx"])
        L.append(f"    {'label':<22}{'class':<26}{'nz':>5}{'nx':>6}{'δ_wT %':>9}{'σ_wT %':>8}{'δ_gT %':>9}"
                 f"{'σ_gT %':>8}{'n_eff':>8}{'vort %':>8}")
        for _, r in g.iterrows():
            L.append(f"    {r['label']:<22}{r['status'][:25]:<26}{r['nz']:>5}{r['nx']:>6}"
                     f"{common.fmt(r['delta_wT'], '+.3f'):>9}{common.fmt(r['sigma_wT'], '.3f'):>8}"
                     f"{common.fmt(r['delta_gT'], '+.3f'):>9}{common.fmt(r['sigma_gT'], '.3f'):>8}"
                     f"{common.fmt(min(r['neff_wT'], r['neff_gT']), '.0f'):>8}{common.fmt(r['vort_diff_pct'], '+.2f'):>8}"
                     + ("  n_eff < 50" if r["neff_flag"] else "") + ("" if r["std_aspect"] else "  N_x != 2 N_z"))
        e = exps[s["point"]]
        L.append(f"    exponents at the node: {e['n_cells']} complete cell(s); α = {common.fmt(e['alpha_cell'], '.4f')} ± "
                 f"{common.fmt(e['alpha_cell_err'], '.4f')}, β = {common.fmt(e['beta_cell'], '.4f')} ± "
                 f"{common.fmt(e['beta_cell_err'], '.4f')}")
        L.append(f"    β - α: cells {common.fmt(e['bma_cell'], '.4f')} ± {common.fmt(e['bma_cell_err'], '.4f')}, "
                 f"direct m = 1 ({e['bma_direct_kind']}) {common.fmt(e['bma_direct'], '.4f')} ± "
                 f"{common.fmt(e['bma_direct_err'], '.4f')}, difference {common.fmt(e['bma_diff'], '+.4f')}")
        L.append(f"    β + α: cells {common.fmt(e['bpa_cell'], '.4f')}, direct ({e['bpa_direct_kind']}) "
                 f"{common.fmt(e['bpa_direct'], '.4f')}; every point converged: {e['all_converged']}")
        L.append("")
    common.write_text("data", L)
    common.write_json("data", dict(eta=eta, studies=st, unusable=unusable, exponents=exps))
    return dict(df=df, prod=prod, studies=st, unusable=unusable, runs=runs, exps=exps, eta=eta)
