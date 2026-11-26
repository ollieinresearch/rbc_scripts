"""Resolution studies (figure H).

``study``
    one row per study (the points marked ``res_check``, as in ``criteria.json`` next to
    the results table): (Nu - 1) / (Nu_inf - 1) from each of the three exact formulas
    against N_z, Nu_inf being the <wT> value of the finest converged run (dashed line,
    shaded ±1%, the criteria's tolerance), markers only; the <wT> dot sits inside the
    hollow ``<|∇T|²>`` diamond so their agreement shows. The vertical line is the dividing
    line of the criteria, drawn against the left edge of the verified run's marker: that
    run and everything right of the line is resolved. Vorticity values beyond the axis
    are drawn as arrows at its edge; runs that are not converged are faded. A narrow
    panel shows the spectral decades D. Without ``criteria.json``, every point with at
    least ``--min-runs`` resolutions, without dividing lines.
``decades``
    at one point, the runs whose D is nearest each target (default 4, 5, 6): (a) their
    time-averaged spectra, (b) the relative Nu error against D for all runs, against the
    finest converged run. Also prints the N_z needed for each target from a linear fit
    D(N_z), which holds for exponential (spectral) convergence.

Points without a converged run are left out, with a message.

D of a run = smallest of D[<E>] over {velocity, temperature} x {Chebyshev n_z,
horizontal k}. Usage::

    python -m rbc.plots.resolution study
    python -m rbc.plots.resolution decades --point "6 -2" --targets 4 5 6
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from rbc import cases as rc
from rbc import style
from rbc.spectra import compare

QOI = [("Nu", "o", r"$\langle wT\rangle$"), ("Nu_gradT", "D", r"$\langle|\nabla T|^2\rangle$"),
       ("Nu_vort", "*", r"$\langle|\omega|^2\rangle$")]
#: Marker style per identity in ``study``: the <wT> dot under the larger hollow <|∇T|²> diamond.
QOI_KW = {"Nu": dict(marker="o", ms=4.5, color="C0", zorder=3),
          "Nu_gradT": dict(marker="D", ms=8.5, mfc="none", mec="C1", mew=1.2, color="C1", zorder=4),
          "Nu_vort": dict(marker="*", ms=8, color="C4", zorder=2)}
#: Half the width of the widest marker, in points: the dividing line is drawn this far left.
MARK_HALF = 8.5 / 2 + 1
D_COLS = ["D_vel_nz", "D_vel_h", "D_temp_nz", "D_temp_h"]


def studies(df, min_runs=3):
    """Every (Ra, Pr) point with several resolutions.

    Parameters
    ----------
    df : pandas.DataFrame
        All results rows (not just production).
    min_runs : int, optional
        Fewest distinct N_z.

    Returns
    -------
    dict
        (log_ra, log_pr) -> rows sorted by N_z, with ``conv`` (:func:`rbc.cases.is_converged`)
        and at least one converged run. ``D_run`` is the one of
        :mod:`rbc.analysis.resolution` (smallest of the x, y and z marginals) where the
        results have it, else the smallest of :data:`D_COLS`. Timestepper and
        safety-factor variants are left out (:mod:`rbc.analysis.variants` compares them).
    """
    df = df.copy()
    if "variant" in df:
        df = df[df["variant"].fillna("").astype(str) == ""]
    fallback = df[[c for c in D_COLS if c in df]].min(axis=1)
    df["D_run"] = df["D_run"].fillna(fallback) if "D_run" in df else fallback
    df["conv"] = df.apply(rc.is_converged, axis=1) if len(df) else []
    out = {}
    for key, g in df.groupby(["log_ra", "log_pr"]):
        if g["nz"].nunique() < min_runs:
            continue
        if not g["conv"].any():
            print(f"Ra=1e{key[0]:g}, Pr=1e{key[1]:g}: no converged run to compare with, left out")
            continue
        out[key] = g.sort_values("nz")
    return out


def reference(g):
    """The finest converged run of a study.

    Parameters
    ----------
    g : pandas.DataFrame
        Runs of one point, sorted by N_z (an entry of :func:`studies`).

    Returns
    -------
    pandas.Series
    """
    return g[g["conv"]].iloc[-1]


def criteria_studies(df, root: Path) -> dict | None:
    """The studies of ``criteria.json`` with their runs.

    Parameters
    ----------
    df : pandas.DataFrame
        All results rows.
    root : pathlib.Path
        Folder of ``criteria.json`` (the results table's).

    Returns
    -------
    dict or None
        (log_ra, log_pr) -> (rows sorted by N_z with ``conv`` and ``status``, the study's
        entry of ``criteria.json``); None without ``criteria.json``.
    """
    from rbc.analysis.criteria import load_rec

    rec = load_rec(root)
    if rec is None:
        return None
    df = df.copy()
    fallback = df[[c for c in D_COLS if c in df]].min(axis=1)
    df["D_run"] = df["D_run"].fillna(fallback) if "D_run" in df else fallback
    out = {}
    for s in rec["studies"]:
        st = {e["label"]: e["status"] for e in s["runs"] if not e["status"].startswith("not used")}
        g = df[(df["dim"] == s["dim"]) & (df["log_ra"] == s["log_ra"]) & (df["log_pr"] == s["log_pr"])
               & df["label"].isin(st)].copy()
        if g.empty:
            continue
        g["status"] = g["label"].map(st)
        g["conv"] = g["status"] != "unconverged"
        out[(s["log_ra"], s["log_pr"])] = (g.sort_values(["nz", "nx"]), s)
    return out


def study_fig(st, out, png):
    """Figure ``resolution_study``: one row per study, (Nu - 1)/(Nu_ref - 1) and decades against N_z.

    Parameters
    ----------
    st : dict
        (log_ra, log_pr) -> (rows, study entry or None): :func:`criteria_studies`, or
        :func:`studies` with None entries.
    out : pathlib.Path
        Output folder.
    png : bool
        Also write a PNG.
    """
    from matplotlib.transforms import ScaledTranslation, blended_transform_factory

    n = len(st)
    w, _ = style.figsize(1.0)
    fig, axes = plt.subplots(n, 2, figsize=(w, 2.1 * n + 0.4), squeeze=False, layout="constrained",
                             gridspec_kw=dict(width_ratios=[4, 1]))
    for i, ((lra, lpr), (g, s)) in enumerate(st.items()):
        ax, axd = axes[i]
        ref = g[g["label"] == s["ref"]].iloc[0] if s else reference(g)
        q1 = ref["Nu"] - 1
        ax.axhspan(0.99, 1.01, color="0.88", zorder=0, lw=0)
        ax.axhline(1, color="0.4", lw=0.8, ls="--", zorder=1)
        fade = ~g["conv"].to_numpy(bool)
        core = np.concatenate([((g[c] - 1) / q1).to_numpy(float) for c in ("Nu", "Nu_gradT")])
        lo, hi = np.nanmin(np.r_[core, 0.99]), np.nanmax(np.r_[core, 1.01])
        pad = 0.08 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        yv = ((g["Nu_vort"] - 1) / q1).to_numpy(float)
        inside = (yv <= hi + pad) & (yv >= lo - pad)
        for col, _, lab in QOI:
            y = ((g[col] - 1) / q1).to_numpy(float)
            if col == "Nu_vort":
                y = np.where(inside, y, np.nan)   # off the axis: drawn as an arrow below
            kw = dict(QOI_KW[col])
            ax.plot(g["nz"][~fade], y[~fade], ls="none", label=lab, **kw)
            if fade.any():
                ax.plot(g["nz"][fade], y[fade], ls="none", alpha=0.3, **kw)
        for sign, mk, edge in ((1, "^", hi + 0.6 * pad), (-1, "v", lo - 0.6 * pad)):
            off = ~inside & (sign * (yv - 1) > 0)
            if off.any():
                ax.plot(g["nz"][off], np.full(off.sum(), edge), ls="none", marker=mk, ms=6, color="C4",
                        mfc="none", zorder=2, label="vorticity beyond the axis" if sign == 1 else None)

        def short(lab):
            return lab.replace("_Gam2_2", "")

        title = rf"$Ra={style.pow10(lra)}$, $Pr={style.pow10(lpr)}$: reference {short(s['ref'] if s else ref['label'])}"
        has_d = any(c in g and g[c].notna().any() for c in D_COLS)
        if s and s.get("verified"):
            v = g[g["label"] == s["verified"]].iloc[0]
            shift = ScaledTranslation(-MARK_HALF / 72, 0, fig.dpi_scale_trans)
            tr = blended_transform_factory(ax.transData + shift, ax.transAxes)
            for a_ in (ax, axd) if has_d else (ax,):
                t_ = blended_transform_factory(a_.transData + shift, a_.transAxes)
                a_.plot([v["nz"], v["nz"]], [0, 1], transform=t_, color="0.2", lw=1, zorder=1,
                        scalex=False, scaley=False)
            ax.annotate("resolved →", (v["nz"], 0.03), xycoords=tr, xytext=(4, 0), textcoords="offset points",
                        fontsize=7, va="bottom", color="0.2")
            title += f", verified {short(s['verified'])}" + (f", dividing line {short(s['divider'])}"
                                                            if s.get("divider") else ", no dividing line")
        elif s:
            title += ", no verified run"
        ax.set_title(title, fontsize=8, loc="left")
        ax.set_ylabel(r"$(Nu-1)/(Nu_\infty-1)$", fontsize=8)
        for c, ls in zip(D_COLS, ["o", "s", "o", "s"]):
            if c in g and g[c].notna().any():
                fld = "vel" if "vel" in c else "temp"
                axd.plot(g["nz"], g[c], ls="none", marker=ls, ms=4, mfc="none" if c.endswith("_h") else None,
                         color="C0" if fld == "vel" else "C2",
                         label={"D_vel_nz": r"$u$, $n_z$", "D_vel_h": r"$u$, $k_h$",
                                "D_temp_nz": r"$b$, $n_z$", "D_temp_h": r"$b$, $k_h$"}[c])
        if not has_d:
            axd.text(0.5, 0.5, "no spectra", transform=axd.transAxes, ha="center", va="center", fontsize=8,
                     color="0.5")
            axd.set_yticks([])
        else:
            axd.set_ylabel(r"decades $D$", fontsize=8)
            axd.legend(fontsize=6, loc="best")
        axd.set_xlim(ax.get_xlim())
        if i == 0:
            hl = ax.get_legend_handles_labels()
        if i == n - 1:
            ax.set_xlabel(style.SYM["Nz"])
            axd.set_xlabel(style.SYM["Nz"])
    fig.legend(*hl, loc="outside upper center", ncol=4, fontsize=7)
    print(style.save(fig, out / "resolution_study", png=png))


def decades_fig(g, targets, out, png, lra, lpr):
    """Figure ``resolution_decades``: spectra at target decades, and Nu error against D.

    Also prints the N_z needed for each target from a linear fit D(N_z), which holds
    for exponential (spectral) convergence.

    Parameters
    ----------
    g : pandas.DataFrame
        Runs of one point (an entry of :func:`studies`).
    targets : list of float
        Decades to show.
    out : pathlib.Path
        Output folder.
    png : bool
        Also write a PNG.
    lra, lpr : float
        log10 Ra and log10 Pr of the point.
    """
    D, nz = g["D_run"].values, g["nz"].values
    ref = reference(g)
    m, b = np.polyfit(nz, D, 1)
    print(f"Ra=1e{lra:g}, Pr=1e{lpr:g}: D ≈ {m:.4f} N_z {b:+.3f}")
    for t in targets:
        print(f"  D = {t}: N_z ≈ {(t - b) / m:.0f}" + ("" if D.min() <= t <= D.max() else "  (extrapolated)"))
    pick = []
    for t in targets:
        i = int(np.argmin(np.abs(D - t)))
        if abs(D[i] - t) > 0.5:
            print(f"  no run within 0.5 decades of D = {t} (nearest D = {D[i]:.2f}, N_z = {nz[i]})")
        pick.append(i)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=style.figsize(1.0, 0.42))
    chosen = sorted(dict.fromkeys(pick), key=lambda i: g.iloc[i]["nz"])
    colours = style.ranked_colours(len(chosen))      # coarse (cheap) red to fine purple
    arrays = []
    for k, i in enumerate(chosen):
        r = g.iloc[i]
        sp = compare.mean_spectra(Path(r["path"]), r.get("t0"))
        if sp is None:
            continue
        n, E, Dv = sp[("vel", "nz")]
        msk = (n >= 1) & (E > 0)
        a1.loglog(n[msk], E[msk], **style.line_kw(colours[k]),
                  label=rf"$N_z={int(r['nz'])}$, $D={r['D_run']:.1f}$")
        arrays.append(E[msk])
    a1.set(xlabel=r"Chebyshev degree $n_z$", ylabel=r"$E_u(n_z)$")
    a1.legend(fontsize=6.5)

    others = g[g["label"] != ref["label"]]
    for col, mk, lab in QOI:
        err = np.abs(others[col] / ref["Nu"] - 1)
        a2.semilogy(others["D_run"], err.clip(lower=1e-12), marker=mk, ls="none", ms=4,
                    mfc="none" if mk == "D" else None, label=lab)
    for i in pick:
        a2.axvline(D[i], color="0.8", lw=0.6, zorder=0)
    a2.set(xlabel=r"decades $D$", ylabel=r"$|Nu-Nu_{\rm ref}|/Nu_{\rm ref}$")
    a2.legend(fontsize=6.5)
    tag = f"ra{lra:g}_pr{lpr:g}"
    print(style.save(fig, out / f"resolution_decades_{tag}", png=png))


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.plots.resolution", description=__doc__.split("\n")[0])
    p.add_argument("figure", choices=("study", "decades"), help="study: Nu and decades against N_z per point; decades: spectra at target decades")
    p.add_argument("--point", help='"logRa logPr" for decades')
    p.add_argument("--targets", type=float, nargs="+", default=[4, 5, 6], help="decades D to compare")
    p.add_argument("--min-runs", type=int, default=3, help="fewest resolutions for a point to count as a study")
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
    df = rc.load_results(a.results, production=False)
    rc.require_columns(df, ["nz", "Nu_gradT", "Nu_vort"], "the resolution figure")
    st = studies(df, a.min_runs)
    if a.figure == "study":
        cs = criteria_studies(df, a.results.parent)
        if cs is None:
            print("no criteria.json next to the results: every point with enough resolutions, no dividing lines")
            cs = {k: (g, None) for k, g in st.items()}
        if not cs:
            raise SystemExit("no resolution study to draw")
        study_fig(cs, a.out, a.png)
    else:
        if not st:
            raise SystemExit("no (Ra, Pr) point has enough resolutions")
        key = tuple(float(v) for v in a.point.split()) if a.point else next(iter(st))
        decades_fig(st[key], a.targets, a.out, a.png, *key)


if __name__ == "__main__":
    main()
