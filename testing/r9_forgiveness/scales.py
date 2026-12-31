"""Task 3: which length scale controls the grid needed for 1% in Nu - 1?

A. Collapse of the six studies
    Each study's N_1% (task 1; the larger of the two formulas, draw by draw) is turned
    into a resolution measure q for each candidate, with lengths from the reference run:

    ==============  =============================================  =====================
    candidate       q(N)                                           where
    ==============  =============================================  =====================
    eta_z           pi eta / h(1/2) = 2 N eta                      bulk, vertical
    eta_h           pi eta / dx = 2 pi N eta / L_x  (N_x = 2N)     horizontal
    etaT_z, etaT_h  the same with eta_theta = eta Pr^(-3/4)
    deltaT_z        pi delta_T / h(delta_T)                        thermal layer edge
    deltau_z        pi delta_u / h(delta_u) (slope definition)     viscous layer edge
    HA_<f>_z        N ln rho / ln 10 (amplitude decades, H-A)       binding feature, any z
    HA_<f>_h        pi d (2N) / (L_x ln 10)                        horizontal, H-A
    HA_temp_meanz   N ln rho_mean / ln 10                          mean thermal layer
    ==============  =============================================  =====================

    with h(z) = (pi / N) sqrt(z (1 - z)), the local Gauss spacing. A good measure needs the
    same q at every study: its scatter is s = SD over studies of log10 q (decades). The
    uncertainty of s is from a bootstrap over studies (resampled with replacement), each
    resampled study contributing one draw of its N_1% (Monte Carlo draws for a point,
    log-uniform draws on an interval). P(s_A < s_B) uses the same draws for every
    candidate. Studies with only an upper bound are left out and listed. With six studies
    or fewer, a difference in s is only meaningful if the bootstrap says so.

B. The Bernstein ellipse of the reference runs
    One measured ln rho fixes an ellipse, not a height. Each candidate feature (width l,
    height z0) predicts ln rho exactly (:func:`.tails.lnrho_exact`); the ratio
    measured / predicted should be the same at every study if that feature binds. The
    inverse, d_eff(z0) from the measured ln rho, is reported as d_eff / l.

C. All production points (automated, quality-checked)
    For every production run whose tail fits pass :mod:`.widths`' checks: log10 d_h
    against log10 l (slope 1 means d is proportional to l) and the scatter of
    log10(d_h / l); the same ellipse ratios as B. Runs that fail are counted, with reasons,
    in ``widths.txt``.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import common, tails

N_BOOT = 4000
CANDIDATES = ("eta_z", "eta_h", "etaT_z", "etaT_h", "deltaT_z", "deltau_z",
              "HA_vel_z", "HA_temp_z", "HA_vel_h", "HA_temp_h", "HA_temp_meanz")
#: (feature width, height) pairs tested against ln rho; names of lengths in :func:`lengths`.
FEATURES = (("eta", "mid"), ("etaT", "mid"), ("eta", "deltaT"), ("eta", "deltau"), ("etaT", "deltaT"),
            ("deltaT", "deltaT"), ("deltau", "deltau"))


def lengths(row) -> dict:
    """Candidate lengths of one run (results or study row), in units of H.

    Parameters
    ----------
    row : pandas.Series or dict
        With ``eta``, ``log_pr``, ``delta_T``, ``delta_u_slope``.

    Returns
    -------
    dict
        ``eta``, ``etaT``, ``deltaT``, ``deltau``, ``mid`` (= 0.5, a height).
    """
    eta = float(row.get("eta", np.nan))
    return dict(eta=eta, etaT=eta * 10.0 ** (-0.75 * float(row["log_pr"])), deltaT=float(row.get("delta_T", np.nan)),
                deltau=float(row.get("delta_u_slope", np.nan)), mid=0.5)


def measure(name: str, N, ln: dict, w, Lx: float):
    """Candidate resolution measure q at N_z = N (N_x = 2N).

    Parameters
    ----------
    name : str
        One of :data:`CANDIDATES`.
    N : float or numpy.ndarray
        N_z.
    ln : dict
        :func:`lengths` of the reference run.
    w : pandas.Series or None
        Tail fits of the reference run (:func:`.widths.fit_run`); NaN for H-A measures if a
        fit failed its checks.
    Lx : float
        Box length.

    Returns
    -------
    float or numpy.ndarray
    """
    N = np.asarray(N, float)
    if name == "eta_z":
        return 2 * N * ln["eta"]
    if name == "eta_h":
        return 2 * np.pi * N * ln["eta"] / Lx
    if name == "etaT_z":
        return 2 * N * ln["etaT"]
    if name == "etaT_h":
        return 2 * np.pi * N * ln["etaT"] / Lx
    if name == "deltaT_z":
        return np.pi * ln["deltaT"] / tails.h_cheb(ln["deltaT"], N)
    if name == "deltau_z":
        return np.pi * ln["deltau"] / tails.h_cheb(ln["deltau"], N)
    if w is None:
        return np.full_like(N, np.nan)
    fld, d = name.split("_")[1], name.split("_")[2]
    if d == "h":
        ok = bool(w[f"{fld}_h_qc"])
        return tails.decades_fourier(w[f"{fld}_h"], 2 * N, Lx) if ok else np.full_like(N, np.nan)
    ok = bool(w[f"{fld}_{d}_qc"])
    return tails.decades_cheb(w[f"{fld}_{d}_rate"], N) if ok else np.full_like(N, np.nan)


def binding_samples(conv: dict, rng) -> tuple[np.ndarray, str]:
    """Draws of the N_z needed for both formulas: the larger of the two, draw by draw.

    Parameters
    ----------
    conv : dict
        formula -> :func:`.convergence_fit.bracket` result for one study.
    rng : numpy.random.Generator
        Random generator.

    Returns
    -------
    samples : numpy.ndarray
        Empty if neither formula has draws.
    note : str
        How the draws were formed.
    """
    s = {f: b["samples"] for f, b in conv.items() if len(b["samples"])}
    if not s:
        return np.array([]), "no draws (bounds only): " + ", ".join(f"{f} {b['kind']}" for f, b in conv.items())
    if len(s) == 1:
        f = next(iter(s))
        other = [g for g in conv if g != f]
        return s[f], f"{f} only ({other[0]} {conv[other[0]]['kind']})" if other else f
    n = max(len(v) for v in s.values())
    a, b = (rng.choice(v, n) for v in s.values())
    return np.maximum(a, b), "max of both formulas"


def collapse(st: list, runs: pd.DataFrame, conv: dict, wst: pd.DataFrame, rng) -> tuple[pd.DataFrame, dict, list]:
    """Part A: q at N_1% per study and candidate, and the scatter of each candidate.

    Parameters
    ----------
    st : list of dict
        Studies.
    runs : pandas.DataFrame
        Study runs.
    conv : dict
        Task 1 results.
    wst : pandas.DataFrame
        Tail fits of the study runs.
    rng : numpy.random.Generator
        Random generator.

    Returns
    -------
    table : pandas.DataFrame
        Per study and candidate: ``q`` (median), ``q_lo``, ``q_hi`` (16-84%).
    summary : dict
        candidate -> ``s``, ``s_lo``, ``s_hi`` (16-84%), ``s_lo95``, ``s_hi95``, ``n``, ``q_med``,
        ``q_max``; ``pairwise`` (P(s_A < s_B)); ``studies`` used.
    excluded : list of str
        Studies left out, with the reason.
    """
    draws, rows, excluded = {}, [], []
    for s in st:
        g = runs[runs["point"] == s["point"]]
        ref = g[g["is_ref"]].iloc[0]
        smp, note = binding_samples(conv[s["point"]], rng)
        if not len(smp):
            excluded.append(f"({s['log_ra']:g}, {s['log_pr']:g}): {note}")
            continue
        wr = wst[(wst["log_ra"] == s["log_ra"]) & (wst["log_pr"] == s["log_pr"]) & (wst["label"] == ref["label"])]
        w = wr.iloc[0] if len(wr) else None
        ln = lengths(ref)
        Lx = float(ref["Lx"]) if np.isfinite(ref.get("Lx", np.nan)) else 2.0
        q = {c: measure(c, smp, ln, w, Lx) for c in CANDIDATES}
        draws[s["point"]] = q
        for c in CANDIDATES:
            v = q[c]
            rows.append(dict(point=s["point"], log_ra=s["log_ra"], log_pr=s["log_pr"], candidate=c, note=note,
                             N_med=float(np.median(smp)), q=float(np.nanmedian(v)) if np.isfinite(v).any() else np.nan,
                             q_lo=float(np.nanpercentile(v, 16)) if np.isfinite(v).any() else np.nan,
                             q_hi=float(np.nanpercentile(v, 84)) if np.isfinite(v).any() else np.nan))
    tab = pd.DataFrame(rows)
    pts = list(draws)
    summ = dict(studies=pts)
    if len(pts) < 2:
        return tab, summ, excluded
    B = N_BOOT
    pick = rng.integers(0, len(pts), size=(B, len(pts)))
    boots = {}
    for c in CANDIDATES:
        qm = np.array([np.log10(tab[(tab["point"] == p) & (tab["candidate"] == c)]["q"].iloc[0]) for p in pts])
        ok = np.isfinite(qm)
        s_hat = float(np.std(qm[ok], ddof=1)) if ok.sum() >= 2 else np.nan
        bs = np.full(B, np.nan)
        if ok.sum() >= 2:
            for b in range(B):
                vals = []
                for i in pick[b]:
                    v = draws[pts[i]][c]
                    v = v[rng.integers(0, len(v))]
                    if np.isfinite(v) and v > 0:
                        vals.append(np.log10(v))
                if len(vals) >= 2:
                    bs[b] = np.std(vals, ddof=1)
        boots[c] = bs
        fin = np.isfinite(bs)
        qv = 10 ** qm[ok]
        summ[c] = dict(s=s_hat, n=int(ok.sum()),
                       s_lo=float(np.percentile(bs[fin], 16)) if fin.any() else np.nan,
                       s_hi=float(np.percentile(bs[fin], 84)) if fin.any() else np.nan,
                       s_lo95=float(np.percentile(bs[fin], 2.5)) if fin.any() else np.nan,
                       s_hi95=float(np.percentile(bs[fin], 97.5)) if fin.any() else np.nan,
                       q_med=float(np.median(qv)) if ok.any() else np.nan, q_max=float(np.max(qv)) if ok.any() else np.nan)
    pw = {}
    for a in CANDIDATES:
        for b in CANDIDATES:
            if a < b:
                both = np.isfinite(boots[a]) & np.isfinite(boots[b])
                pw[f"{a} < {b}"] = float(np.mean(boots[a][both] < boots[b][both])) if both.any() else np.nan
    summ["pairwise"] = pw
    return tab, summ, excluded


def ellipse(rows: pd.DataFrame, fits: pd.DataFrame) -> pd.DataFrame:
    """Part B/C: measured ln rho against each candidate feature, and d_eff / l.

    Parameters
    ----------
    rows : pandas.DataFrame
        Runs (results-like rows with eta, log_pr, delta_T, delta_u_slope, log_ra, label).
    fits : pandas.DataFrame
        Their tail fits.

    Returns
    -------
    pandas.DataFrame
        Per run, field (vel_z, temp_z, temp_meanz) and feature: ``measured``, ``predicted``,
        ``ratio``, ``d_eff`` (at the feature's height), ``d_eff_over_l``.
    """
    out = []
    for _, r in rows.iterrows():
        f = fits[(fits["log_ra"] == r["log_ra"]) & (fits["log_pr"] == r["log_pr"]) & (fits["label"] == r["label"])]
        if not len(f):
            continue
        f = f.iloc[0]
        ln = lengths(r)
        for fld in ("vel_z", "temp_z", "temp_meanz"):
            if not bool(f[f"{fld}_qc"]):
                continue
            m = float(f[f"{fld}_rate"])
            for lw, zh in FEATURES:
                l, z0 = ln[lw], ln[zh]
                if not (np.isfinite(l) and np.isfinite(z0) and 0 < z0 < 1):
                    continue
                pred = float(tails.lnrho_exact(z0, l))
                de = tails.d_from_lnrho(m, z0)
                out.append(dict(log_ra=r["log_ra"], log_pr=r["log_pr"], label=r["label"], field=fld,
                                feature=f"{lw}@{zh}", measured=m, predicted=pred, ratio=m / pred,
                                d_eff=de, d_eff_over_l=de / l))
    return pd.DataFrame(out)


def horizontal(rows: pd.DataFrame, fits: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Part C: horizontal d against each length over many runs.

    Parameters
    ----------
    rows : pandas.DataFrame
        Production rows.
    fits : pandas.DataFrame
        Their tail fits.

    Returns
    -------
    table : pandas.DataFrame
        Per run and field: d_h and each length.
    summary : dict
        ``<field>_<length>`` -> ``n``, ``slope``, ``slope_err``, ``scatter`` (SD of log10(d/l)),
        ``median_ratio``.
    """
    tab = []
    for _, r in rows.iterrows():
        f = fits[(fits["log_ra"] == r["log_ra"]) & (fits["log_pr"] == r["log_pr"]) & (fits["label"] == r["label"])]
        if not len(f):
            continue
        f = f.iloc[0]
        for fld in ("vel", "temp"):
            if bool(f[f"{fld}_h_qc"]):
                tab.append(dict(log_ra=r["log_ra"], log_pr=r["log_pr"], label=r["label"], field=fld,
                                d=float(f[f"{fld}_h"]), **{k: v for k, v in lengths(r).items() if k != "mid"}))
    tab = pd.DataFrame(tab)
    summ = {}
    if not len(tab):
        return tab, summ
    for fld in ("vel", "temp"):
        t = tab[tab["field"] == fld]
        for l in ("eta", "etaT", "deltaT", "deltau"):
            u = t[np.isfinite(t[l]) & (t[l] > 0) & (t["d"] > 0)]
            if len(u) < 3:
                summ[f"{fld}_{l}"] = dict(n=int(len(u)))
                continue
            x, y = np.log10(u[l].values), np.log10(u["d"].values)
            A = np.vstack([np.ones_like(x), x]).T
            coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
            r = y - A @ coef
            s2 = float(r @ r / (len(y) - 2)) if len(y) > 2 else np.nan
            cov = s2 * np.linalg.inv(A.T @ A)
            summ[f"{fld}_{l}"] = dict(n=int(len(u)), slope=float(coef[1]), slope_err=float(np.sqrt(cov[1, 1])),
                                      scatter=float(np.std(y - x, ddof=1)), median_ratio=float(10 ** np.median(y - x)))
    return tab, summ


def _ell_summary(e: pd.DataFrame) -> dict:
    """Scatter (SD of log10 ratio) and median ratio per field and feature."""
    out = {}
    if not len(e):
        return out
    for (fld, feat), g in e.groupby(["field", "feature"]):
        lr = np.log10(g["ratio"].values)
        out[f"{fld} {feat}"] = dict(n=int(len(g)), scatter=float(np.std(lr, ddof=1)) if len(g) > 1 else np.nan,
                                    median_ratio=float(10 ** np.median(lr)),
                                    median_d_eff_over_l=float(np.nanmedian(g["d_eff_over_l"])))
    return out


def run(st, runs, conv, wres: dict, prod: pd.DataFrame | None, plot: bool = True) -> dict:
    """Parts A to C; write ``out/scales*`` and the figures.

    Parameters
    ----------
    st : list of dict
        Studies.
    runs : pandas.DataFrame
        Study runs.
    conv : dict
        Task 1 results.
    wres : dict
        :func:`.widths.run` result.
    prod : pandas.DataFrame or None
        Production rows (part C), or None.
    plot : bool, optional
        Write figures.

    Returns
    -------
    dict
        ``table``, ``summary``, ``excluded``, ``ellipse_ref``, ``ellipse_ref_summary``,
        ``prod_h``, ``prod_h_summary``, ``prod_ellipse_summary``, ``best`` (candidate with the
        smallest s).
    """
    rng = np.random.default_rng(common.SEED)
    tab, summ, excl = collapse(st, runs, conv, wres["study"], rng)
    refs = runs[runs["is_ref"]]
    eref = ellipse(refs, wres["study"])
    eref_s = _ell_summary(eref)
    out = dict(table=tab, summary=summ, excluded=excl, ellipse_ref=eref, ellipse_ref_summary=eref_s)
    common.write_csv("scales_collapse", tab)
    common.write_csv("scales_ellipse_reference", eref)
    if prod is not None and "prod" in wres and len(wres["prod"]):
        ph, phs = horizontal(prod, wres["prod"])
        pe = ellipse(prod, wres["prod"])
        out.update(prod_h=ph, prod_h_summary=phs, prod_ellipse_summary=_ell_summary(pe), prod_ellipse=pe)
        common.write_csv("scales_production_horizontal", ph)
        common.write_csv("scales_production_ellipse", pe)
    ranked = sorted([c for c in CANDIDATES if c in summ and np.isfinite(summ[c]["s"])], key=lambda c: summ[c]["s"])
    out["best"] = ranked[0] if ranked else None
    out["ranked"] = ranked

    L = ["R9 task 3: which scale controls N_1% (testing/r9_forgiveness/scales.py)", "",
         f"A. Collapse over studies: q at N_1% (the larger of the two formulas). s = SD over studies of log10 q, "
         f"decades; bootstrap over studies ({N_BOOT} draws, seed {common.SEED}).",
         f"   Studies used: {len(summ.get('studies', []))}" + (f"; left out: {excl}" if excl else ""), "",
         f"   {'candidate':<15}{'n':>3}{'s':>8}{'16-84%':>16}{'2.5-97.5%':>18}{'median q':>11}{'max q':>9}"]
    for c in ranked + [c for c in CANDIDATES if c not in ranked]:
        if c not in summ:
            continue
        v = summ[c]
        L.append(f"   {c:<15}{v['n']:>3}{common.fmt(v['s'], '.3f'):>8}   {common.fmt(v['s_lo'], '.3f')}-"
                 f"{common.fmt(v['s_hi'], '.3f'):<7}   {common.fmt(v['s_lo95'], '.3f')}-{common.fmt(v['s_hi95'], '.3f'):<9}"
                 f"{common.fmt(v['q_med'], '.3g'):>11}{common.fmt(v['q_max'], '.3g'):>9}")
    if len(ranked) >= 2:
        L.append("")
        L.append("   P(s of the best < s of each other), paired bootstrap:")
        for c in ranked[1:]:
            a, b = sorted((ranked[0], c))
            p = summ["pairwise"].get(f"{a} < {b}", np.nan)
            p = p if a == ranked[0] else 1 - p
            L.append(f"     {ranked[0]} vs {c}: {common.fmt(p, '.2f')}")
    L += ["", "   q at N_1% per study (median, 16-84%):"]
    for p, g in tab.groupby("point", sort=False):
        L.append(f"   ({g['log_ra'].iloc[0]:g}, {g['log_pr'].iloc[0]:g})  N_1% median {g['N_med'].iloc[0]:.1f} "
                 f"({g['note'].iloc[0]})")
        L.append("     " + ", ".join(f"{r['candidate']} {common.fmt(r['q'], '.3g')} [{common.fmt(r['q_lo'], '.3g')}, "
                                      f"{common.fmt(r['q_hi'], '.3g')}]" for _, r in g.iterrows()))
    L += ["", "B. Ellipse of the reference runs: measured ln rho / ln rho predicted by a feature (width@height)",
          f"   {'field feature':<28}{'n':>3}{'scatter':>9}{'median ratio':>14}{'median d_eff/l':>16}"]
    for k, v in sorted(eref_s.items(), key=lambda kv: (kv[1]["scatter"] if np.isfinite(kv[1]["scatter"]) else 9)):
        L.append(f"   {k:<28}{v['n']:>3}{common.fmt(v['scatter'], '.3f'):>9}{common.fmt(v['median_ratio'], '.3g'):>14}"
                 f"{common.fmt(v['median_d_eff_over_l'], '.3g'):>16}")
    if "prod_h_summary" in out:
        L += ["", "C. All production runs that pass the tail-fit checks",
              "   Horizontal d against each length: log10 d = a + slope log10 l; scatter = SD of log10(d / l)",
              f"   {'field_length':<16}{'n':>4}{'slope':>8}{'±':>7}{'scatter':>9}{'median d/l':>12}"]
        for k, v in out["prod_h_summary"].items():
            L.append(f"   {k:<16}{v['n']:>4}{common.fmt(v.get('slope'), '.3f'):>8}{common.fmt(v.get('slope_err'), '.3f'):>7}"
                     f"{common.fmt(v.get('scatter'), '.3f'):>9}{common.fmt(v.get('median_ratio'), '.3g'):>12}")
        L += ["", "   Ellipse ratios over all production runs:",
              f"   {'field feature':<28}{'n':>4}{'scatter':>9}{'median ratio':>14}"]
        for k, v in sorted(out["prod_ellipse_summary"].items(),
                           key=lambda kv: (kv[1]["scatter"] if np.isfinite(kv[1]["scatter"]) else 9)):
            L.append(f"   {k:<28}{v['n']:>4}{common.fmt(v['scatter'], '.3f'):>9}{common.fmt(v['median_ratio'], '.3g'):>14}")
    if len(summ.get("studies", [])) <= 6:
        L += ["", f"Note: {len(summ.get('studies', []))} studies. Read s with its bootstrap interval; overlapping "
                  "intervals mean the studies cannot tell those candidates apart."]
    common.write_text("scales", L)
    common.write_json("scales", dict(summary=summ, excluded=excl, ellipse_ref_summary=eref_s, best=out["best"],
                                     ranked=ranked, prod_h_summary=out.get("prod_h_summary"),
                                     prod_ellipse_summary=out.get("prod_ellipse_summary")))
    if plot and len(tab):
        _plot(tab, summ, st)
        if "prod_h" in out and len(out["prod_h"]):
            _plot_prod(out["prod_h"])
    return out


def _plot(tab: pd.DataFrame, summ: dict, st: list) -> None:
    """q at N_1% per study for each candidate: a flat row of points is a collapse."""
    import matplotlib.pyplot as plt
    common.use_style()
    cols = common.study_colours((s["log_ra"], s["log_pr"]) for s in st)
    cands = [c for c in CANDIDATES if c in summ]
    if not cands:
        return
    nc = 4
    nr = int(np.ceil(len(cands) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(3.6 * nc, 2.9 * nr), squeeze=False)
    order = sorted({(r.log_ra, r.log_pr) for r in tab.itertuples()}, key=lambda p: (common.study_cost(*p), p[0]))
    for ax, c in zip(axs.ravel(), cands):
        g = tab[tab["candidate"] == c]
        for i, p in enumerate(order):
            r = g[(g["log_ra"] == p[0]) & (g["log_pr"] == p[1])]
            if not len(r) or not np.isfinite(r["q"].iloc[0]):
                continue
            r = r.iloc[0]
            ax.errorbar(i, r["q"], yerr=[[r["q"] - r["q_lo"]], [r["q_hi"] - r["q"]]], fmt="o", color=cols[p], ms=6,
                        capsize=2)
        ax.set_yscale("log")
        v = summ[c]
        ax.set_title(f"{c}: s = {common.fmt(v['s'], '.2f')} [{common.fmt(v['s_lo'], '.2f')}, "
                     f"{common.fmt(v['s_hi'], '.2f')}]", fontsize=9)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels([f"{a:g},{b:g}" for a, b in order], fontsize=7, rotation=45)
    for ax in axs.ravel()[len(cands):]:
        ax.axis("off")
    fig.suptitle("Resolution measure q at N_1% per study (log Ra, log Pr), cheapest left; s = SD of log10 q "
                 "(16-84% bootstrap)", fontsize=9)
    common.save(fig, "scales_collapse")


def _plot_prod(ph: pd.DataFrame) -> None:
    """Horizontal d of every quality-checked production run against each length."""
    import matplotlib.pyplot as plt
    from rbc import style
    common.use_style()
    fig, axs = plt.subplots(2, 4, figsize=(14, 6.5))
    for i, fld in enumerate(("vel", "temp")):
        t = ph[ph["field"] == fld]
        for j, l in enumerate(("eta", "etaT", "deltaT", "deltau")):
            ax = axs[i, j]
            for _, r in t.iterrows():
                ax.loglog(r[l], r["d"], **style.category_kw(r["log_pr"], "pr"))
            if len(t):
                lo, hi = np.nanmin(t[l]), np.nanmax(t[l])
                if np.isfinite(lo) and lo > 0:
                    x = np.array([lo, hi])
                    ax.loglog(x, x * np.nanmedian(t["d"] / t[l]), "k:", lw=0.8)
            ax.set_xlabel(l)
            ax.set_ylabel(f"d_h ({fld})")
    fig.suptitle("Horizontal analyticity width d against each length, production runs passing the checks; "
                 "colour by Pr (red Pr = 1, violet lowest); dotted: d proportional to l", fontsize=9)
    common.save(fig, "scales_production_horizontal")
