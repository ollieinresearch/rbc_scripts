"""Task 1: a continuous N_1% per study and formula, from the runs that bracket 1%.

The reference is the study's production run (:func:`rbc.analysis.criteria.studies`), as
the paper uses it: δ is measured against the finest converged run, not an extrapolated
limit. Only runs with N_x = 2 N_z enter N_1%, so N is N_z; the others are shown apart.

Bracket (finest crossing)
    Sort the used standard-aspect runs by N_z and append the reference (δ = 0). The
    bracket is the finest pair (c, f) of neighbours with |δ_c| >= 1% > |δ_f|.

Point estimate
    If both |δ_c| and |δ_f| exceed 2σ and δ_c, δ_f have the same sign, log|δ| is taken to
    be linear in N between them (local exponential convergence, assumed only on that
    interval)::

        N_1% = N_c + (N_f - N_c) ln|δ_c| / (ln|δ_c| - ln|δ_f|)      (δ in %)

    Its uncertainty is from :data:`N_MC` draws δ ~ N(δ, σ²) of both runs (fixed seed),
    keeping the draws that still bracket 1% with the same sign; the 16th, 50th and 84th
    percentiles and the fraction kept are reported.

Interval only
    If δ_f is within 2σ of zero (or f is the reference), log|δ_f| has no meaning: N_1% is
    reported as the interval [N_c, N_f]. Also flagged: ``c_uncertain`` when |δ_c| - 2σ_c < 1
    (the coarse run may itself be within 1%).

Bounds
    No used run reaches 1%: N_1% <= the coarsest N_z (``upper bound``). No bracket because
    every used run is above 1%: N_1% lies between the finest of them and the reference.

Global fit (diagnostic only, never used for N_1%)
    Weighted least squares of ln|δ| against N (exponential) and against ln N (algebraic)
    over runs with |δ| > 2σ, weights from σ/|δ|; AICc where the degrees of freedom allow.
    It shows whether the coarse runs follow the same law as those near 1%.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import common

TOL = 1.0
N_MC = 4000


def bracket(g: pd.DataFrame, f: str, rng) -> dict:
    """N_1% of one study and formula.

    Parameters
    ----------
    g : pandas.DataFrame
        The study's runs (:func:`.data.study_runs`).
    f : str
        Formula, ``wT`` or ``gT``.
    rng : numpy.random.Generator
        For the Monte Carlo draws.

    Returns
    -------
    dict
        ``kind`` (point, interval, upper bound, between finest and reference, none),
        ``N``, ``N_lo``, ``N_hi`` (16th and 84th percentiles, or the interval ends),
        ``mc_kept``, ``c``, ``f`` (labels), ``c_uncertain``, ``samples`` (draws for later
        steps; for an interval, log-uniform draws on it).
    """
    use = g[g["used"] & g["std_aspect"]].sort_values("nz")
    ref = g[g["is_ref"]].iloc[0]
    seq = [(int(r["nz"]), r[f"delta_{f}"], r[f"sigma_{f}"], r["label"]) for _, r in use.iterrows()]
    seq.append((int(ref["nz"]), 0.0, 0.0, ref["label"]))
    seq = [s for s in seq if np.isfinite(s[1])]
    out = dict(kind="none", N=np.nan, N_lo=np.nan, N_hi=np.nan, mc_kept=np.nan, c=None, f=None,
               c_uncertain=False, samples=np.array([]))
    if len(seq) < 2:
        return out
    pairs = [(a, b) for a, b in zip(seq[:-1], seq[1:]) if abs(a[1]) >= TOL > abs(b[1])]
    if not pairs:
        if all(abs(s[1]) < TOL for s in seq[:-1]):
            out.update(kind="upper bound", N_hi=float(seq[0][0]))
        else:
            fin = [s for s in seq[:-1] if abs(s[1]) >= TOL][-1]
            out.update(kind="between finest and reference", N_lo=float(fin[0]), N_hi=float(seq[-1][0]), c=fin[3],
                       f=seq[-1][3])
            out["samples"] = np.exp(rng.uniform(np.log(fin[0]), np.log(seq[-1][0]), N_MC))
        return out
    (Nc, dc, sc, lc), (Nf, df, sf, lf) = pairs[-1]
    out.update(c=lc, f=lf, c_uncertain=bool(abs(dc) - 2 * sc < TOL))
    sig_f = lf != ref["label"] and abs(df) > 2 * sf and np.sign(df) == np.sign(dc)
    if not (sig_f and abs(dc) > 2 * sc):
        out.update(kind="interval", N_lo=float(Nc), N_hi=float(Nf))
        out["samples"] = np.exp(rng.uniform(np.log(Nc), np.log(Nf), N_MC))
        return out
    interp = lambda a, b: Nc + (Nf - Nc) * np.log(np.abs(a)) / (np.log(np.abs(a)) - np.log(np.abs(b)))
    a = dc + sc * rng.standard_normal(N_MC)
    b = df + sf * rng.standard_normal(N_MC)
    keep = (np.abs(a) >= TOL) & (np.abs(b) < TOL) & (np.sign(a) == np.sign(b)) & (np.abs(b) > 0)
    smp = interp(a[keep], b[keep])
    out.update(kind="point", N=float(interp(dc, df)), mc_kept=float(keep.mean()), samples=smp)
    if smp.size:
        out.update(N_lo=float(np.percentile(smp, 16)), N_hi=float(np.percentile(smp, 84)))
    return out


def global_fit(g: pd.DataFrame, f: str) -> dict:
    """Diagnostic fits of ln|δ| against N and ln N over the significant used runs.

    Parameters
    ----------
    g : pandas.DataFrame
        The study's runs.
    f : str
        Formula.

    Returns
    -------
    dict
        ``n``; per model (``exp``, ``alg``): ``coef`` (intercept, slope), ``aicc`` (NaN without
        degrees of freedom).
    """
    u = g[g["used"] & g["std_aspect"]]
    u = u[np.abs(u[f"delta_{f}"]) > 2 * u[f"sigma_{f}"]]
    out = dict(n=int(len(u)))
    if len(u) < 2:
        return out
    y = np.log(np.abs(u[f"delta_{f}"].values))
    w = (np.abs(u[f"delta_{f}"].values) / u[f"sigma_{f}"].values) ** 2   # 1 / var(ln|δ|)
    for name, x in (("exp", u["nz"].values.astype(float)), ("alg", np.log(u["nz"].values.astype(float)))):
        A = np.vstack([np.ones_like(x), x]).T
        W = np.sqrt(w)
        coef, *_ = np.linalg.lstsq(A * W[:, None], y * W, rcond=None)
        chi2 = float(np.sum(w * (y - A @ coef) ** 2))
        n, k = len(y), 2
        aicc = chi2 + 2 * k + (2 * k * (k + 1) / (n - k - 1) if n - k - 1 > 0 else np.nan)
        out[name] = dict(coef=coef.tolist(), chi2=chi2, aicc=aicc)
    return out


def run(st: list, runs: pd.DataFrame, plot: bool = True) -> dict:
    """N_1% for every study and both formulas; write ``out/convergence*`` and the figure.

    Parameters
    ----------
    st : list of dict
        Studies (:func:`rbc.analysis.criteria.studies`).
    runs : pandas.DataFrame
        Study runs.
    plot : bool, optional
        Write ``figures/convergence.pdf``.

    Returns
    -------
    dict
        point -> formula -> :func:`bracket` result (with ``fit``: :func:`global_fit`).
    """
    rng = np.random.default_rng(common.SEED)
    res, rows = {}, []
    for s in st:
        g = runs[runs["point"] == s["point"]]
        res[s["point"]] = {}
        for f in ("wT", "gT"):
            b = bracket(g, f, rng)
            b["fit"] = global_fit(g, f)
            res[s["point"]][f] = b
            rows.append(dict(point=s["point"], log_ra=s["log_ra"], log_pr=s["log_pr"], formula=f,
                             **{k: v for k, v in b.items() if k not in ("samples", "fit")},
                             verified=s["verified"], divider=s.get("divider")))
    tab = pd.DataFrame(rows)
    common.write_csv("convergence", tab)
    L = ["R9 task 1: N_1% from the bracketing runs (testing/r9_forgiveness/convergence_fit.py)", "",
         "Reference: each study's production run. N = N_z, runs with N_x = 2 N_z only. Point: log|δ| linear in N "
         "between the bracket (both |δ| > 2σ); 16-84% from Monte Carlo. Otherwise an interval or a bound.", "",
         f"{'point':<14}{'formula':<8}{'kind':<30}{'N_1%':>8}{'lo':>8}{'hi':>8}{'MC kept':>9}  bracket (coarse -> fine)"
         "   repo verified / dividing line"]
    for _, r in tab.iterrows():
        L.append(f"({r['log_ra']:g}, {r['log_pr']:g}){'':<6}{r['formula']:<8}{r['kind']:<30}{common.fmt(r['N'], '.1f'):>8}"
                 f"{common.fmt(r['N_lo'], '.1f'):>8}{common.fmt(r['N_hi'], '.1f'):>8}{common.fmt(r['mc_kept'], '.2f'):>9}"
                 + (f"  {r['c']} -> {r['f']}" if r["c"] else "  -")
                 + ("  (coarse run may be within 1%)" if r["c_uncertain"] else "")
                 + f"   {r['verified']} / {r['divider']}")
    L += ["", "Global fits (diagnostic): slope of ln|δ| per N_z (exp) and per ln N_z (alg), AICc"]
    for s in st:
        p = s["point"]
        for f, b in res[p].items():
            fit = b["fit"]
            p_txt = f"({s['log_ra']:g}, {s['log_pr']:g})"
            if "exp" in fit:
                L.append(f"  {p_txt:<14}{f:<4} n = {fit['n']}: exp slope {fit['exp']['coef'][1]:.4g} (AICc "
                         f"{common.fmt(fit['exp']['aicc'], '.3g')}), alg slope {fit['alg']['coef'][1]:.3g} "
                         f"(AICc {common.fmt(fit['alg']['aicc'], '.3g')})")
            else:
                L.append(f"  {p_txt:<14}{f:<4} n = {fit['n']}: too few significant runs")
    common.write_text("convergence", L)
    common.write_json("convergence", {p: {f: {k: v for k, v in b.items() if k != "samples"} for f, b in d.items()}
                                      for p, d in res.items()})
    if plot:
        _plot(st, runs, res)
    return res


def _plot(st: list, runs: pd.DataFrame, res: dict) -> None:
    """|δ| against N_z per study, both formulas, with the brackets and diagnostic fits."""
    import matplotlib.pyplot as plt
    common.use_style()
    order = sorted(st, key=lambda s: (common.study_cost(s["log_ra"], s["log_pr"]), s["log_ra"]))
    cols = common.study_colours((s["log_ra"], s["log_pr"]) for s in st)
    n = len(order)
    fig, axs = plt.subplots(2, max(1, (n + 1) // 2), figsize=(4.2 * max(1, (n + 1) // 2), 7.4), squeeze=False)
    for ax, s in zip(axs.T.ravel() if n > 1 else axs.ravel(), order):
        g = runs[(runs["point"] == s["point"]) & ~runs["is_ref"]]
        c = cols[(s["log_ra"], s["log_pr"])]
        for f, mk in (("wT", "o"), ("gT", "s")):
            for _, r in g.iterrows():
                d, sg = r[f"delta_{f}"], r[f"sigma_{f}"]
                if not np.isfinite(d):
                    continue
                face = c if d < 0 else "white"
                if not r["used"]:
                    face, ec = "none", "0.6"
                else:
                    ec = c
                ax.errorbar(r["nz"], abs(d), yerr=sg, fmt=mk if r["std_aspect"] else "D", mfc=face, mec=ec,
                            ecolor=ec, ms=6, capsize=2, lw=1)
            b = res[s["point"]][f]
            if b["kind"] == "point":
                ax.axvline(b["N"], color=c, ls="-" if f == "wT" else "--", lw=1)
                ax.axvspan(b["N_lo"], b["N_hi"], color=c, alpha=0.12)
            elif np.isfinite(b["N_lo"]) or np.isfinite(b["N_hi"]):
                lo = b["N_lo"] if np.isfinite(b["N_lo"]) else ax.get_xlim()[0]
                ax.axvspan(lo, b["N_hi"], color=c, alpha=0.06, hatch="//" if f == "wT" else "\\\\")
            fit = b["fit"]
            if "exp" in fit:
                nn = np.linspace(g["nz"].min(), g["nz"].max(), 50)
                a0, a1 = fit["exp"]["coef"]
                ax.plot(nn, np.exp(a0 + a1 * nn), color=c, lw=0.8, ls=":" if f == "wT" else "-.")
        ax.axhline(TOL, color="k", lw=0.8)
        ax.set_yscale("log")
        ax.set_title(f"log Ra = {s['log_ra']:g}, log Pr = {s['log_pr']:g}")
        ax.set_xlabel("N_z")
    for ax in axs[:, 0]:
        ax.set_ylabel("|δ| (% of Nu - 1)")
    fig.suptitle("Circles ⟨wT⟩, squares ⟨|∇T|²⟩; filled: Nu low, open: Nu high; grey: not used; "
                 "diamonds: N_x ≠ 2 N_z;\nlines: N_1% point (solid wT, dashed gT) with 16-84% band; hatched: interval only;"
                 " dotted: diagnostic exponential fit", fontsize=8)
    common.save(fig, "convergence")
