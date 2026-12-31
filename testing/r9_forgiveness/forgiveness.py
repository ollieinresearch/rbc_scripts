"""Task 4: does dynamical forgiveness (hypothesis H-B) predict the Nu error?

H-B: in free-fall units ν = sqrt(Pr/Ra) and κ = 1/sqrt(Ra Pr), so at fixed κ,
∂ log Ra / ∂ log ν = -1 and ∂ log Pr / ∂ log ν = +1, and
∂ log(Nu - 1)/∂ log ν = -β + α = -(β - α). If under-resolution acts like an error δν_eff in
small-scale dissipation, the Nu error is δ ≈ -(β - α) δ log ν_eff: proportional to |β - α|,
with sign(δ) = -sign(β - α) sign(δν_eff) at every study if δν_eff has one sign.
β + α (the κ direction at fixed ν) is the thermal control.

β - α is a property of the point, the same for every run of a study, so pooled run-level
correlations mostly reflect how coarse each study's runs are. The tests are therefore:

1. Pooled Spearman correlations of |δ| with each predictor, as the prompt asks, with
   confidence intervals from a bootstrap that resamples whole studies.
2. Leave-one-study-out prediction of log10|δ| for runs with |δ| > 2σ:
   M0: a + b D;  M1: log10|β - α| + a + b D (H-B as a fixed offset);
   M2: a + b D + c log10|β - α|. D is the H-A resolution measure of the run: the smallest
   over fields and directions passing the checks of the amplitude decades available at the
   run's own grid with the reference run's widths (N_z ln rho_ref / ln 10, and
   pi d_ref N_x / (L_x ln 10)). RMSE on the held-out study, averaged over studies.
3. Study level (n = number of studies): the mean residual of M0 per study against
   log10|β - α|, Spearman with the exact permutation p-value (all n! orders).
4. Signs: sign(mean δ of significant runs) · sign(β - α) per study.

Both β - α estimators of :mod:`.data` (cell mean and direct m = 1 secant) are used.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from . import common, tails

N_BOOT = 2000


def predictors(st, runs: pd.DataFrame, exps: dict, wst: pd.DataFrame) -> pd.DataFrame:
    """One row per used run and formula with δ and every predictor.

    Parameters
    ----------
    st : list of dict
        Studies.
    runs : pandas.DataFrame
        Study runs.
    exps : dict
        point -> :func:`.data.node_exponents`.
    wst : pandas.DataFrame
        Tail fits of the study runs.

    Returns
    -------
    pandas.DataFrame
        ``point``, ``label``, ``formula``, ``nz``, ``nx``, ``delta``, ``sigma``, ``sig``
        (|δ| > 2σ), ``vort`` (|vort_diff_pct|), ``bma_cell``, ``bma_direct``, ``bpa_cell``,
        ``D_HA`` (and ``D_HA_at``), ``D_run`` (repository energy decades of the run itself).
    """
    out = []
    for s in st:
        g = runs[runs["point"] == s["point"]]
        ref = g[g["is_ref"]].iloc[0]
        wr = wst[(wst["log_ra"] == s["log_ra"]) & (wst["log_pr"] == s["log_pr"]) & (wst["label"] == ref["label"])]
        w = wr.iloc[0] if len(wr) else None
        e = exps[s["point"]]
        Lx = float(ref["Lx"]) if np.isfinite(ref.get("Lx", np.nan)) else 2.0
        for _, r in g[g["used"]].iterrows():
            DA = {}
            if w is not None:
                for fld in ("vel", "temp"):
                    if bool(w[f"{fld}_h_qc"]):
                        DA[f"{fld}_h"] = float(tails.decades_fourier(w[f"{fld}_h"], r["nx"], Lx))
                    if bool(w[f"{fld}_z_qc"]):
                        DA[f"{fld}_z"] = float(tails.decades_cheb(w[f"{fld}_z_rate"], r["nz"]))
            at = min(DA, key=DA.get) if DA else None
            for f in ("wT", "gT"):
                d, sg = r[f"delta_{f}"], r[f"sigma_{f}"]
                if not np.isfinite(d):
                    continue
                out.append(dict(point=s["point"], log_ra=s["log_ra"], log_pr=s["log_pr"], label=r["label"],
                                formula=f, nz=r["nz"], nx=r["nx"], delta=d, sigma=sg, sig=abs(d) > 2 * sg,
                                vort=abs(r["vort_diff_pct"]), bma_cell=e["bma_cell"], bma_direct=e["bma_direct"],
                                bpa_cell=e["bpa_cell"], D_HA=DA[at] if at else np.nan, D_HA_at=at,
                                D_run=r.get("D_run", np.nan)))
    return pd.DataFrame(out)


def boot_spearman(t: pd.DataFrame, x: str, y: str, rng) -> dict:
    """Spearman ρ of two columns with a bootstrap over studies.

    Parameters
    ----------
    t : pandas.DataFrame
        Rows (one study per ``point``).
    x, y : str
        Columns (absolute values are taken).
    rng : numpy.random.Generator
        Random generator.

    Returns
    -------
    dict
        ``n``, ``rho``, ``lo``, ``hi`` (2.5 and 97.5%), ``n_studies``.
    """
    t = t[np.isfinite(t[x]) & np.isfinite(t[y])]
    if len(t) < 3 or t[x].nunique() < 2:
        return dict(n=int(len(t)), rho=np.nan, lo=np.nan, hi=np.nan, n_studies=int(t["point"].nunique()))
    rho = spearmanr(np.abs(t[x]), np.abs(t[y])).correlation
    pts = t["point"].unique()
    groups = {p: t[t["point"] == p] for p in pts}
    bs = []
    for _ in range(N_BOOT):
        tb = pd.concat([groups[p] for p in rng.choice(pts, len(pts))])
        if tb[x].nunique() > 1 and tb[y].nunique() > 1:
            bs.append(spearmanr(np.abs(tb[x]), np.abs(tb[y])).correlation)
    bs = np.array(bs)
    return dict(n=int(len(t)), rho=float(rho), lo=float(np.nanpercentile(bs, 2.5)) if bs.size else np.nan,
                hi=float(np.nanpercentile(bs, 97.5)) if bs.size else np.nan, n_studies=int(len(pts)))


def _fit(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Least-squares coefficients."""
    return np.linalg.lstsq(X, y, rcond=None)[0]


def loso(t: pd.DataFrame, bma: str) -> dict:
    """Leave-one-study-out RMSE of models M0, M1, M2 (see the module docstring).

    Parameters
    ----------
    t : pandas.DataFrame
        Significant rows with finite D_HA and β - α.
    bma : str
        Column of β - α to use.

    Returns
    -------
    dict
        model -> mean held-out RMSE (decades); ``n_studies``, ``n``.
    """
    t = t[np.isfinite(t["D_HA"]) & np.isfinite(t[bma]) & (t[bma] != 0)]
    pts = t["point"].unique()
    out = dict(n=int(len(t)), n_studies=int(len(pts)))
    if len(pts) < 3:
        return out
    y = np.log10(np.abs(t["delta"].values))
    D = t["D_HA"].values
    lb = np.log10(np.abs(t[bma].values))
    err = {"M0": [], "M1": [], "M2": []}
    for p in pts:
        te = (t["point"] == p).values
        tr = ~te
        X0 = np.vstack([np.ones(tr.sum()), D[tr]]).T
        c0 = _fit(X0, y[tr])
        c1 = _fit(X0, y[tr] - lb[tr])
        X2 = np.vstack([np.ones(tr.sum()), D[tr], lb[tr]]).T
        c2 = _fit(X2, y[tr]) if len(np.unique(lb[tr])) > 1 else np.array([np.nan] * 3)
        p0 = c0[0] + c0[1] * D[te]
        p1 = lb[te] + c1[0] + c1[1] * D[te]
        p2 = c2[0] + c2[1] * D[te] + c2[2] * lb[te]
        for k, pr in (("M0", p0), ("M1", p1), ("M2", p2)):
            err[k].append(float(np.sqrt(np.mean((y[te] - pr) ** 2))))
    out.update({k: float(np.nanmean(v)) for k, v in err.items()})
    return out


def exact_perm_spearman(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Spearman ρ with the exact two-sided permutation p-value (all orders; n <= 8).

    Parameters
    ----------
    x, y : numpy.ndarray
        Values (n <= 8).

    Returns
    -------
    rho, p : float
    """
    n = len(x)
    if n < 3 or n > 8:
        return np.nan, np.nan
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    r0 = spearmanr(x, y).correlation
    cnt, tot = 0, 0
    for perm in itertools.permutations(range(n)):
        r = spearmanr(rx, ry[list(perm)]).correlation
        cnt += abs(r) >= abs(r0) - 1e-12
        tot += 1
    return float(r0), cnt / tot


def run(st, runs, exps, wres: dict, plot: bool = True) -> dict:
    """All tests of H-B; write ``out/forgiveness*`` and the figures.

    Parameters
    ----------
    st : list of dict
        Studies.
    runs : pandas.DataFrame
        Study runs.
    exps : dict
        Exponents at the study nodes.
    wres : dict
        :func:`.widths.run` result.
    plot : bool, optional
        Write figures.

    Returns
    -------
    dict
        ``table`` and per formula the correlations, LOSO, study-level and sign results.
    """
    rng = np.random.default_rng(common.SEED)
    t = predictors(st, runs, exps, wres["study"])
    t["bma_x_vort"] = np.abs(t["bma_cell"]) * t["vort"]
    common.write_csv("forgiveness_runs", t)
    res = dict(table=t)
    L = ["R9 task 4: does β - α predict the Nu error? (testing/r9_forgiveness/forgiveness.py)", "",
         f"Used runs of every study, both formulas. Bootstrap over studies, {N_BOOT} draws, seed {common.SEED}. "
         "D_HA: amplitude decades at the run's grid with the reference's widths (smallest passing field/direction).", ""]
    preds = [("bma_cell", "|β - α| (cells)"), ("bma_direct", "|β - α| (direct m = 1)"), ("bpa_cell", "|β + α| (control)"),
             ("vort", "|vorticity gap|"), ("bma_x_vort", "|β - α| x |vorticity gap|"), ("D_HA", "D_HA (H-A decades)"),
             ("D_run", "D_run (repo energy decades)")]
    for f in ("wT", "gT"):
        tf = t[t["formula"] == f]
        r = dict()
        L.append(f"Formula {f}: {len(tf)} runs, {int(tf['sig'].sum())} with |δ| > 2σ, {tf['point'].nunique()} studies")
        for subset, tt in (("all", tf), ("significant", tf[tf["sig"]])):
            L.append(f"  Spearman of |δ| with ({subset} runs):")
            r[subset] = {}
            for col, name in preds:
                b = boot_spearman(tt, col, "delta", rng)
                r[subset][col] = b
                L.append(f"    {name:<32} n = {b['n']:>3}  ρ = {common.fmt(b['rho'], '+.2f')}  "
                         f"95% [{common.fmt(b['lo'], '+.2f')}, {common.fmt(b['hi'], '+.2f')}]")
        sig = tf[tf["sig"]]
        r["loso"] = {b: loso(sig, b) for b in ("bma_cell", "bma_direct")}
        L.append("  Leave-one-study-out RMSE of log10|δ| (decades), significant runs:")
        for b, v in r["loso"].items():
            L.append(f"    {b}: n = {v['n']}, studies {v['n_studies']}: M0 (D only) {common.fmt(v.get('M0'), '.3f')}, "
                     f"M1 (+ log|β-α| offset) {common.fmt(v.get('M1'), '.3f')}, M2 (+ c log|β-α|) "
                     f"{common.fmt(v.get('M2'), '.3f')}")
        u = sig[np.isfinite(sig["D_HA"])]
        r["study_level"] = {}
        if len(u) >= 3:
            c0 = _fit(np.vstack([np.ones(len(u)), u["D_HA"].values]).T, np.log10(np.abs(u["delta"].values)))
            u = u.assign(res=np.log10(np.abs(u["delta"])) - (c0[0] + c0[1] * u["D_HA"]))
            m = u.groupby("point").agg(res=("res", "mean"), bma_cell=("bma_cell", "first"),
                                       bma_direct=("bma_direct", "first"))
            for b in ("bma_cell", "bma_direct"):
                mm = m[np.isfinite(m[b]) & (m[b] != 0)]
                rho, p = exact_perm_spearman(np.log10(np.abs(mm[b].values)), mm["res"].values)
                r["study_level"][b] = dict(n=int(len(mm)), rho=rho, p=p)
                L.append(f"  Study level, mean M0 residual against log10|β - α| ({b}): n = {len(mm)}, "
                         f"ρ = {common.fmt(rho, '+.2f')}, exact permutation p = {common.fmt(p, '.3f')}")
        signs = []
        for p, g in sig.groupby("point"):
            bma = g["bma_cell"].iloc[0]
            sd = np.sign(g["delta"].mean())
            signs.append(dict(point=f"({g['log_ra'].iloc[0]:g}, {g['log_pr'].iloc[0]:g})", mean_delta=float(g["delta"].mean()), bma_cell=float(bma),
                              product=float(sd * np.sign(bma))))
        r["signs"] = signs
        prods = {s["product"] for s in signs if np.isfinite(s["product"])}
        L.append("  Signs, sign(mean δ) x sign(β - α) per study: "
                 + ", ".join(f"{s['point']} {s['product']:+.0f}" for s in signs)
                 + (f" -> {'consistent' if len(prods) == 1 else 'mixed'}" if signs else " (no significant runs)"))
        L.append("")
        res[f] = r
    common.write_text("forgiveness", L)
    common.write_json("forgiveness", {f: res[f] for f in ("wT", "gT")})
    if plot and len(t):
        _plot(t, st)
    return res


def _plot(t: pd.DataFrame, st: list) -> None:
    """|δ| against |β - α| x |vorticity gap|, against D_HA, and |δ| / |β - α| against D_HA."""
    import matplotlib.pyplot as plt
    common.use_style()
    cols = common.study_colours((s["log_ra"], s["log_pr"]) for s in st)
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
    for i, f in enumerate(("wT", "gT")):
        tf = t[t["formula"] == f]
        for _, r in tf.iterrows():
            c = cols[(r["log_ra"], r["log_pr"])]
            kw = dict(fmt="o", mfc=c if r["sig"] else "white", mec=c, ecolor=c, ms=5, capsize=2)
            axs[i, 0].errorbar(r["bma_x_vort"], abs(r["delta"]), yerr=r["sigma"], **kw)
            axs[i, 1].errorbar(r["D_HA"], abs(r["delta"]), yerr=r["sigma"], **kw)
            bma = abs(r["bma_cell"])
            if np.isfinite(bma) and bma > 0:
                axs[i, 2].errorbar(r["D_HA"], abs(r["delta"]) / bma, yerr=r["sigma"] / bma, **kw)
        for ax, xl in zip(axs[i], ("|β - α| x |vorticity gap| (%)", "D_HA (amplitude decades)", "D_HA")):
            ax.set_yscale("log")
            ax.axhline(1.0, color="k", lw=0.6) if xl != "D_HA" else None
            ax.set_xlabel(xl)
        axs[i, 0].set_xscale("log")
        axs[i, 0].set_ylabel(f"|δ| ({f}, % of Nu - 1)")
        axs[i, 2].set_ylabel(f"|δ| / |β - α| ({f})")
    for s in sorted(st, key=lambda s: common.study_cost(s["log_ra"], s["log_pr"])):
        axs[0, 0].plot([], [], "o", color=cols[(s["log_ra"], s["log_pr"])], label=f"({s['log_ra']:g}, {s['log_pr']:g})")
    axs[0, 0].legend(fontsize=7)
    fig.suptitle("Filled: |δ| > 2σ; open: within noise. H-B predicts the right column collapses onto one curve.",
                 fontsize=9)
    common.save(fig, "forgiveness")
