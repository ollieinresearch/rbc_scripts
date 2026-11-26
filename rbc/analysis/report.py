"""The three per-run reports in ``outputs/``, each a ``.txt`` and a ``.pdf``.

``observables``
    The numbers, for a quick look: Nu from the three identities, Re and Pe with their
    standard errors, and the boundary layers (thicknesses, Re_s, Re_τ). The PDF has the
    instantaneous and running-mean Nu and Re.
``integrity``
    Whether to trust them. A verdict line first (``OK``, or ``CHECK`` with the rules
    that failed), then the convergence statistics, the resolution screening and the run's
    health (gaps and rollbacks in the output, changes of grid or timestepper, jobs on
    several clusters, stop reasons, ``PRUNE_HOLD``). The PDF has the batch means, the
    blocking plot, the MSER-5 statistic, τ_int, the profiles and the resolution pages.
``resources``
    What the run cost, per job and in total, from ``jobs/jobs.csv`` (estimated from the
    output for jobs older than the log). The PDF has core-hours against simulated time.

Built from ``outputs/*.json`` plus the time series (recomputed if not passed in), and
written by :mod:`rbc.analysis.pipeline` after each analysis. Usage::

    python -m rbc.analysis.report RUN_DIR [--no-plot]

The verdict uses the convergence rule (:data:`rbc.analysis.nusselt.CRITERIA` and the
thirds rule) and the run-health checks. The resolution screening is reported but not part
of the verdict until a threshold has been calibrated (``testing/``).
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import h5py
import numpy as np

from rbc import io, jobs
from rbc.analysis import nusselt as nm

#: Files the reports replace; removed when the reports are written so no stale copy is left
#: (except in v2 runs, whose ``info.txt`` came from the old scripts and is kept).
OBSOLETE = ("info.txt", "info.pdf", "profiles.pdf", "resolution.txt", "resolution.pdf")
GAP_FACTOR = 10          # a gap longer than this many sample spacings is flagged
LINE = "-" * 88


def _read(p: Path) -> dict:
    """A JSON file as a dict ({} if missing)."""
    return json.loads(p.read_text()) if p.exists() else {}


def boundary_layers(res: dict, prof: dict) -> dict:
    """Boundary-layer numbers for the observables report.

    In free-fall units the viscosity is ν = (Pr/Ra)^(1/2). With U_peak the peak of the
    horizontal rms velocity and S_w its wall gradient (``uh_peak``, ``u_wall_slope``):
    Re_s = U_peak δ_u / ν = U_peak² (Ra/Pr)^(1/2) / S_w with the slope thickness
    δ_u = U_peak / S_w; and, with the friction velocity u_τ = (ν S_w)^(1/2) and the
    half-height h = 1/2, Re_τ = u_τ h / ν = (1/2) S_w^(1/2) (Ra/Pr)^(1/4).

    Parameters
    ----------
    res : dict
        ``nusselt.json``.
    prof : dict
        ``profiles.json``.

    Returns
    -------
    dict
        ``Pe``, ``Re_s``, ``Re_tau``, ``Re_tau_Pr``, ``dT_du`` (δ_T / δ_u slope); keys
        are absent when their inputs are.
    """
    Ra, Pr = res.get("Ra", np.nan), res.get("Pr", np.nan)
    out = {}
    if "Re" in res:
        out["Pe"] = res["Re"]["Re"] * Pr
    if prof.get("uh_peak") and prof.get("u_wall_slope"):
        U, S = prof["uh_peak"], prof["u_wall_slope"]
        out["Re_s"] = U ** 2 * np.sqrt(Ra / Pr) / S
        out["Re_tau"] = 0.5 * np.sqrt(S) * (Ra / Pr) ** 0.25
        out["Re_tau_Pr"] = out["Re_tau"] * Pr
    if prof.get("delta_T") and prof.get("delta_u_slope"):
        out["dT_du"] = prof["delta_T"] / prof["delta_u_slope"]
    return out


def set_history(run: Path) -> list[dict]:
    """Time span of each ``analysis`` set (one per job), for the health checks.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    list of dict
        ``set``, ``t0``, ``t1``, ``n``, ``dt`` (median sample spacing), in set order.
    """
    out = []
    for f in io.set_files(run / "analysis", "analysis"):
        try:
            t = io.times(f)
        except OSError:
            continue
        if t is not None and t.size:
            out.append(dict(set=io.set_number(f), t0=float(t[0]), t1=float(t[-1]), n=int(t.size),
                            dt=float(np.median(np.diff(t))) if t.size > 1 else np.nan))
    return out


def no_spectra_reason(run: Path) -> str:
    """Why a run has no resolution screening, for the integrity report.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    str
    """
    from rbc.spectra import core as cs
    sp = Path(run) / "spectra"
    if cs.spectra_files(run):
        return "no resolution.json (spectra files exist: rerun the analysis)"
    if sp.is_dir() and any(sp.glob("*.npz")):
        return "spectra/: old .npz files only, not used (made before the coefficient spectra; not comparable)"
    if sp.is_dir():
        return "spectra/ has no spectra files"
    return "no spectra/ folder"


def health(run: Path, res: dict) -> list[tuple[bool, str]]:
    """Run-health checks: ``(ok, message)`` for each.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    res : dict
        ``nusselt.json``.

    Returns
    -------
    list of tuple
        A failed check (``ok`` False) makes the verdict CHECK.
    """
    from rbc import cases as rc

    out = []
    sets = set_history(run)
    dt = np.nanmedian([s["dt"] for s in sets]) if sets else np.nan
    roll, gaps, overlap = [], [], 0.0
    for i in range(1, len(sets)):
        prev, s = sets[i - 1], sets[i]
        if any(s["t0"] < q["t0"] for q in sets[:i]):
            roll.append(f"s{s['set']} starts at t = {s['t0']:.4g}, before s{prev['set']} (t = {prev['t0']:.4g})")
        elif s["t0"] > prev["t1"] + GAP_FACTOR * dt:
            gaps.append(f"t = {prev['t1']:.4g} to {s['t0']:.4g} (between s{prev['set']} and s{s['set']})")
        else:
            overlap += max(0.0, prev["t1"] - s["t0"])
    out.append((not roll, "rollbacks in analysis/: " + ("; ".join(roll) + " (the later set replaces "
                "the earlier data from its start on)" if roll else "none")))
    out.append((not gaps, "gaps in analysis/: " + ("; ".join(gaps) if gaps else
                f"none (restart overlaps total {overlap:.3g} time units, replaced by the later set)")))
    rows = jobs.read(run)
    if rows:
        seq = [r["cluster"] for r in rows if r.get("cluster")]
        switches = sum(a != b for a, b in zip(seq, seq[1:]))
        grids = sorted({(r.get("nx"), r.get("ny"), r.get("nz")) for r in rows if r.get("nz")})
        steppers = sorted({r["stepper"] for r in rows if r.get("stepper")})
        stops = Counter(r.get("stop_reason") or "?" for r in rows)
        origin = (run / "origin.txt").read_text().strip() if (run / "origin.txt").exists() else None
        out.append((switches <= 1 and (origin is None or not seq or seq[-1] == origin),
                    f"clusters in jobs.csv, in order: {' -> '.join(c for i, c in enumerate(seq) if not i or c != seq[i - 1]) or '?'}"
                    + (f"; origin.txt: {origin}" if origin else "")
                    + ("" if switches <= 1 else " (moved back and forth: check no two clusters wrote to this run)")))
        out.append((len(grids) <= 1, "grids in jobs.csv: " + ", ".join("x".join(g) for g in grids)))
        out.append((len(steppers) <= 1, "timesteppers in jobs.csv: " + (", ".join(steppers) or "not recorded")))
        out.append(("nonfinite" not in stops, f"stop reasons over {len(rows)} jobs: "
                    + ", ".join(f"{k} {v}" for k, v in stops.most_common())))
        if jobs.legacy_conflict(run):
            out.append((False, "both outputs/jobs.csv and jobs/jobs.csv exist: merge them by hand"))
    else:
        out.append((True, "no jobs.csv (jobs older than the log): see resources.txt for the estimate"))
    hold = run / "PRUNE_HOLD"
    out.append((not hold.exists(), "PRUNE_HOLD: " + (hold.read_text().strip().splitlines()[-1] if hold.exists()
                                                     else "none")))
    cfg = rc.run_config(run)
    mism = cfg["mismatch"]
    out.append((not mism, "label and params.conf: " + ("; ".join(mism) if mism else "agree")))
    fmt = res.get("format", "v3")
    out.append((fmt == cfg["code"], f"analysis files: {fmt} format, label says {cfg['code']}"
                + ("" if fmt == cfg["code"] else " (add or remove the _v2 suffix of the folder)")))
    return out


def rules(res: dict) -> list[tuple[str, bool, str]]:
    """Convergence rules of the verdict: ``(name, passed, detail)``.

    Parameters
    ----------
    res : dict
        ``nusselt.json``.

    Returns
    -------
    list of tuple
    """
    c = res.get("criteria", nm.CRITERIA)
    q = res.get("convergence_qoi", nm.CONVERGENCE_QOI)
    val = lambda k, f: ", ".join(f(res[x][k]) for x in q)
    out = [("thirds", all(res[x]["spread_pct"] < 1.0 for x in q),
            f"thirds spread {val('spread_pct', lambda v: f'{v:.3f}%')} (< 1%)"),
           ("SE", all(res[x]["rel_se"] <= c["rel_se"] for x in q),
            f"overlapping batch-means SE {val('rel_se', lambda v: f'{100 * v:.3f}%')} of Nu-1 "
            f"(<= {100 * c['rel_se']:g}%)"),
           ("n_eff", all(res[x]["n_eff"] >= c["n_eff"] for x in q),
            f"effective samples {val('n_eff', lambda v: f'{v:.0f}')} (>= {c['n_eff']:g})"),
           ("sections", all(res[x]["p_sections"] >= c["p_sections"] for x in q),
            f"thirds consistent, p = {val('p_sections', lambda v: f'{v:.3f}')} (>= {c['p_sections']:g})"),
           ("drift", all(abs(res[x]["drift_z"]) < c["drift_z"] for x in q),
            f"trend {val('drift_z', lambda v: f'{v:+.1f}')} sigma (|.| < {c['drift_z']:g})")]
    tol = 0.01 * (res["t1"] - res["t0"])
    out.append(("transient", res["t0"] >= res["t0_mser"] - tol,
                f"window starts at {res['t0']:.4g}, MSER-5 end of transient {res['t0_mser']:.4g}"))
    return out


def verdict(res: dict, checks: list[tuple[bool, str]]) -> str:
    """The first line of ``integrity.txt``.

    Parameters
    ----------
    res : dict
        ``nusselt.json``.
    checks : list of tuple
        From :func:`health`.

    Returns
    -------
    str
        ``"OK"`` or ``"CHECK: <failed rules>"``.
    """
    failed = [n for n, ok, _ in rules(res) if not ok]
    failed += [m.split(":")[0] for ok, m in checks if not ok]
    return "OK" if not failed else "CHECK: " + ", ".join(failed)


def _header(run: Path, res: dict) -> list[str]:
    """Run, parameters and window lines shared by the reports."""
    return [f"{run}",
            f"Ra = {res['Ra']:.4g}, Pr = {res['Pr']:.4g}; simulated t = {res['t_start']:.4g} to {res['t_end']:.4g}",
            f"Averaging window: t = {res['t0']:.4g} to {res['t1']:.4g} ({res['T_avg']:.4g} time units, "
            f"{res['n_samples']} samples); MSER-5 end of transient {res['t0_mser']:.4g}", LINE]


def observables_text(run: Path, res: dict, prof: dict, verd: str) -> list[str]:
    """Lines of ``observables.txt``.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    res, prof : dict
        ``nusselt.json`` and ``profiles.json`` ({} if absent).
    verd : str
        From :func:`verdict`.

    Returns
    -------
    list of str
    """
    L = _header(run, res)
    names = {"avg_wT": "<wT>          ", "avg_grad_T_sq": "<|grad T|^2>  ", "avg_vorticity_sq": "<|omega|^2>   "}
    L.append("Nusselt number (± batch-means standard error)")
    for k, name in names.items():
        if k in res:
            r = res[k]
            note = "" if k in res["convergence_qoi"] else \
                f"   reported only ({res.get('vort_diff_pct', np.nan):+.3f}% of Nu-1 from <wT>)"
            L.append(f"  Nu from {name} {r['Nu']:.6f} ± {r['se']:.2g}   ({100 * r['rel_se']:.3f}% of Nu-1){note}")
    if "plates" in res:
        pl = res["plates"]
        L.append(f"  plates: bottom {pl['Nu_bot']:.6f}, top {pl['Nu_top']:.6f}")
    if np.isfinite(res.get("qoi_spread_pct", np.nan)):
        L.append(f"  <wT> vs <|grad T|^2>: {res['qoi_spread_pct']:.3f}% of Nu-1")
    elif res.get("format") == "v2":
        L.append("  (Dedalus v2 run: only <wT> was written, so there is no second identity to compare)")
    bl = boundary_layers(res, prof)
    if "Re" in res:
        L += ["", "Reynolds and Peclet numbers",
              f"  Re = (Ra/Pr <|u|^2>)^(1/2)   {res['Re']['Re']:.6g} ± {res['Re']['se']:.2g}",
              f"  Pe = Re Pr                  {bl['Pe']:.6g}"]
    if prof:
        L += ["", f"Boundary layers (time-mean profiles, mean of both plates; t = {prof['t0']:.4g} to {prof['t1']:.4g})",
              f"  delta_T = 1/(2 Nu_wall)                  {prof['delta_T']:.5g}",
              *([f"  delta_T_rms (peak of theta_rms)          {prof['delta_T_rms']:.5g}"] if "delta_T_rms" in prof else []),
              *([f"  delta_u (peak of u_h,rms)                {prof['delta_u']:.5g}",
                 f"  delta_u_slope = U_peak / S_w             {prof['delta_u_slope']:.5g}",
                 f"  U_peak = {prof['uh_peak']:.5g}, wall shear rate S_w = {prof['u_wall_slope']:.5g}",
                 f"  delta_T / delta_u_slope                  {bl.get('dT_du', np.nan):.4g}",
                 f"  Re_s = U_peak^2 (Ra/Pr)^(1/2) / S_w      {bl.get('Re_s', np.nan):.5g}",
                 f"  Re_tau = (1/2) S_w^(1/2) (Ra/Pr)^(1/4)   {bl.get('Re_tau', np.nan):.5g}   (h = H/2)",
                 f"  Re_tau Pr                                {bl.get('Re_tau_Pr', np.nan):.4g}",
                 f"  Re from the profiles                     {prof['Re_rms']:.6g}"]
                if "delta_u" in prof else
                ["  horizontal-velocity layers: not available (this v2 run wrote no <v^2> profile)"])]
    L += [LINE, f"Integrity: {verd} (integrity.txt)"]
    return L


def integrity_text(run: Path, res: dict, prof: dict, rs: dict, checks: list, verd: str) -> list[str]:
    """Lines of ``integrity.txt``.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    res, prof, rs : dict
        ``nusselt.json``, ``profiles.json`` and ``resolution.json`` ({} if absent).
    checks : list of tuple
        From :func:`health`.
    verd : str
        From :func:`verdict`.

    Returns
    -------
    list of str
    """
    from rbc.analysis import resolution

    L = [f"VERDICT: {verd}", ""] + _header(run, res)
    stat = res.get("converged_stat")
    L.append(f"Converged (converged_stat, on {' and '.join(res['convergence_qoi'])}: SE, n_eff, sections and drift "
             f"must pass): {'yes' if stat else 'no'}")
    reported = ("thirds", "transient")
    L += [f"  [{'ok' if ok else 'FAIL'}] {name}: {detail}" + (" (reported; not part of converged_stat)"
                                                              if name in reported else "")
          for name, ok, detail in rules(res)]
    if stat and not res.get("converged", True):
        L.append("  FLAG: converged_stat passes but the thirds-within-1% check fails")
    L += ["", "Details per identity"]
    for k in nm.QOI:
        if k not in res:
            continue
        r = res[k]
        L += [f"  {k}" + ("" if k in res["convergence_qoi"] else " (reported only, not a convergence check)"),
              "    thirds: " + ", ".join(f"{v:.5f}" for v in r["sections"]) + f"  (spread {r['spread_pct']:.3f}% of Nu-1)",
              f"    Nu = {r['Nu']:.6f} ± {r['se']:.2g}, overlapping blocks of {r['block_len']:.3g} "
              f"({r['n_blocks']} block lengths; the SE itself is uncertain by {100 * r['se_rel_uncertainty']:.0f}%; "
              f"non-overlapping blocks give {r.get('se_nbm', np.nan):.2g})",
              f"    neighbouring block means correlate at r = {r.get('block_r1', np.nan):+.2f} "
              f"(scatter about ±{1 / np.sqrt(r['n_blocks']):.2f} even for independent blocks; "
              "a value near 0 does not show the blocks are long enough)",
              f"    tau_int = {r['tau_int']:.3g}, n_eff = {r['n_eff']:.0f}; autocorrelation SE {r['se_tau']:.2g} "
              "(for comparison, not used)",
              f"    sections p = {r['p_sections']:.3f}; trend over the window {r['drift_pct']:+.3f}% of Nu-1 "
              f"({r['drift_z']:+.1f} sigma)"]
    if "Re" in res:
        r = res["Re"]
        L.append(f"  Re = {r['Re']:.6g} ± {r['se']:.2g} ({100 * r['rel_se']:.3f}%), n_eff = {r['n_eff']:.0f}, "
                 f"trend {r['drift_z']:+.1f} sigma (reported only)")
    L += ["", LINE, "Resolution screening (reported; not part of the verdict until testing/ calibrates a threshold)"]
    if rs:
        L += ["  " + x for x in resolution.text(rs)]
    else:
        L.append("  " + no_spectra_reason(run) + ": not available")
    if prof:
        L += ["", "  Chebyshev nodes in the bottom boundary layer: "
              + ", ".join(f"{k[2:]} {v}" for k, v in prof.items() if k.startswith("n_delta"))]
        if "Nu_flux_spread_pct" in prof:
            L.append(f"  total heat flux Nu(z): mean {prof['Nu_flux_mean']:.5g}, spread over z "
                     f"{prof['Nu_flux_spread_pct']:.3f}% (flat when converged)")
    L += ["", LINE, "Run health"]
    L += [f"  [{'ok' if ok else 'CHECK'}] {m}" for ok, m in checks]
    return L


def resources_text(run: Path) -> list[str]:
    """Lines of ``resources.txt``: one line per job and the totals.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    list of str
    """
    from rbc import resources

    num = lambda v: float(v) if v not in (None, "") else np.nan
    rows = jobs.read(run)
    L = [f"{run}", LINE,
         f"{'job':>10} {'cluster':<9}{'nodes':>5}{'ranks':>7}{'wall h':>8}{'core-h':>10}{'t start':>10}{'t end':>10}"
         f"{'t/wall-h':>10}{'s/iter':>9}  stop / pruned"]
    for r in rows:
        wall = num(r.get("wall_s")) / 3600
        span = num(r.get("t_end")) - num(r.get("t_start"))
        it = num(r.get("iter_end")) - num(r.get("iter_start"))
        spi = num(r.get("loop_s")) / it if it and it > 0 else np.nan
        L.append(f"{r.get('job_id', ''):>10} {r.get('cluster', '')[:8]:<9}{r.get('nodes', ''):>5}{r.get('ranks', ''):>7}"
                 f"{wall:8.2f}{num(r.get('core_hours')):10.1f}{num(r.get('t_start')):10.4g}{num(r.get('t_end')):10.4g}"
                 f"{span / wall if wall > 0 else np.nan:10.3g}{spi:9.3g}  {r.get('stop_reason', '')}"
                 + (f" / {r['pruned']}" if r.get("pruned") else ""))
    if not rows:
        L.append("  (no jobs.csv: the totals below are estimated from the output sets)")
    s = resources.summary(run)
    L += [LINE, f"jobs (output sets): {s.get('n_jobs', 0)}; simulated {s.get('t_run', np.nan):.4g} time units in "
          f"{s.get('iterations', 0)} steps (mean dt {s.get('dt_mean', np.nan):.3g})",
          f"wall time {s.get('wall_hours', np.nan):.1f} h; core-hours {s.get('core_hours', np.nan):.0f} "
          f"({s.get('core_hours_source', 'none')}); "
          f"{s.get('core_hours', np.nan) / s['t_run'] if s.get('t_run') else np.nan:.3g} core-hours per time unit"]
    return L


def _thin(n: int, max_pts: int = 20000) -> int:
    """Stride that leaves about ``max_pts`` points."""
    return max(1, n // max_pts)


def _ylim(y: np.ndarray, pad: float = 0.05) -> tuple[float, float]:
    """Axis limits enclosing ``y`` with a margin of ``pad`` of its range on each side.

    Parameters
    ----------
    y : numpy.ndarray
        Values (NaN ignored).
    pad : float, optional
        Margin, as a fraction of the range.

    Returns
    -------
    tuple of float
    """
    lo, hi = float(np.nanmin(y)), float(np.nanmax(y))
    m = pad * (hi - lo) or pad * max(abs(hi), 1.0)
    return lo - m, hi + m


def observables_figure(res: dict, s: dict):
    """``observables.pdf``: instantaneous and running-mean Nu (each identity) and Re.

    The instantaneous panels take their y range from the window only, so a transient
    before it (drawn in grey) may run off the panel.

    Parameters
    ----------
    res, s : dict
        Outputs of :func:`rbc.analysis.nusselt.compute`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt

    rows = [k for k in nm.QOI if k in s] + (["avg_K"] if "avg_K" in s else [])
    fig, axes = plt.subplots(len(rows), 2, figsize=(14, 2.6 * len(rows)), squeeze=False, layout="constrained")
    t, ta = s["t"], s["t_all"]
    k, ka = _thin(t.size), _thin(ta.size)
    for ax, key in zip(axes, rows):
        inst, cumu = s[key]
        if key == "avg_K":
            scale = np.sqrt(res["Ra"] / res["Pr"])
            ax[0].plot(ta[::ka], scale * np.sqrt(s["K_all"][::ka]), lw=0.5, color="0.6", label="whole run")
            ax[0].plot(t[::k], scale * np.sqrt(inst[::k]), lw=0.6, color="C0", label="window")
            ax[0].set_ylim(*_ylim(scale * np.sqrt(inst)))
            ax[0].set_ylabel(r"$Re(t)$")
            val, se, name = res["Re"]["Re"], res["Re"]["se"], r"$Re$"
        else:
            r = res[key]
            if key in s["nu_all"]:
                ax[0].plot(ta[::ka], s["nu_all"][key][::ka], lw=0.5, color="0.6", label="whole run")
            ax[0].plot(t[::k], inst[::k], lw=0.6, color="C0", label="window")
            ax[0].set_ylim(*_ylim(inst))
            for (a, b), v in zip(nm.section_bounds(t, nm.N_SECTIONS), r["sections"]):
                ax[0].hlines(v, t[a], t[b], color="k", lw=1)
            ax[0].set_ylabel(f"$Nu$ via {nm.QOI[key][1]}")
            val, se, name = r["Nu"], r["se"], "$Nu$"
            if key not in res["convergence_qoi"]:
                ax[0].set_title("reported only (not a convergence check)", fontsize=9)
        ax[0].legend(fontsize=8, loc="lower right")
        ax[1].plot(t[1::k], cumu[::k], color="C0")
        ax[1].axhspan(val - se, val + se, color="C1", alpha=0.2, lw=0)
        ax[1].axhline(val, color="C1", lw=0.8)
        ax[1].set_ylabel("running mean")
        ax[1].set_title(f"{name} $= {val:.6g} \\pm {se:.2g}$ (band: standard error)", fontsize=10)
    for a in axes[-1]:
        a.set_xlabel(r"$t$")
    return fig


def convergence_figure(res: dict, s: dict):
    """First page of ``integrity.pdf``: how the standard error and the window were chosen.

    One row per checked identity: the series cut into the blocks behind the standard
    error (alternate blocks shaded, each block's mean as a segment, the ±SE band); the
    blocking plot (SE against block length, the chosen length marked); the running
    τ_int. Last row: the whole run with the window start and the MSER-5 point, the MSER-5
    statistic over the starts it tries (the first half of the record), and the mean against the window start, with the band
    for its difference from the mean over the window used
    (:func:`rbc.analysis.nusselt.t0_scan`).

    Parameters
    ----------
    res, s : dict
        Outputs of :func:`rbc.analysis.nusselt.compute`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt

    q = list(res["convergence_qoi"])
    fig, axes = plt.subplots(len(q) + 1, 3, figsize=(17, 3.4 * (len(q) + 1)), layout="constrained")
    t = s["t"]
    k = _thin(t.size)
    for row, key in zip(axes, q):
        r = res[key]
        y = s[key][0]
        _, blk, _ = nm.batch_means(t, y, r["n_blocks"])
        ax = row[0]
        ax.plot(t[::k], y[::k], lw=0.4, color="0.55")
        for i, ((a, b), m) in enumerate(zip(nm.section_bounds(t, r["n_blocks"]), blk)):
            if i % 2:
                ax.axvspan(t[a], t[b], color="C0", alpha=0.08, lw=0)
            ax.hlines(m, t[a], t[b], color="C0", lw=1.6)
        ax.axhspan(r["Nu"] - r["se"], r["Nu"] + r["se"], color="C1", alpha=0.3, lw=0)
        ax.axhline(r["Nu"], color="C1", lw=0.8)
        ax.set_ylabel(f"$Nu$ via {nm.QOI[key][1]}")
        ax.set_title(f"{r['n_blocks']} blocks, band ±SE; neighbouring block means "
                     f"r = {r.get('block_r1', np.nan):+.2f}", fontsize=9)
        ax = row[1]
        L, se, err = s["blocking"][key]
        ax.errorbar(L, 100 * se / (r["Nu"] - 1), yerr=100 * err / (r["Nu"] - 1), fmt="o-", ms=3, lw=0.8, capsize=2)
        ax.axvline(r["block_len"], color="C3", ls="--", lw=0.9, label="block length used")
        ax.axhline(100 * r["rel_se"], color="C1", lw=0.8,
                   label=f"SE used (overlapping blocks): {100 * r['rel_se']:.3f}%")
        ax.set_xscale("log")
        ax.set_xlabel("block length")
        ax.set_ylabel("SE of the mean (% of Nu-1)")
        ax.set_title("blocking plot: levels off once blocks are independent", fontsize=9)
        ax.legend(fontsize=8)
        ax = row[2]
        W, taus = s["tau"][key]
        keep = W <= max(40 * r["tau_int"], 2 * r["block_len"])
        ax.plot(W[keep], taus[keep], lw=0.9)
        ax.axhline(r["tau_int"], color="C1", ls=":", lw=0.8, label=r"$\tau_{\rm int}$ (Sokal)")
        ax.axvline(r["block_len"], color="C3", ls="--", lw=0.8, label="block length")
        ax.set_xlabel(r"window $W$")
        ax.set_ylabel(r"running $\tau(W)$")
        ax.legend(fontsize=8)
    ta = s["t_all"]
    ka = _thin(ta.size)
    ax0, ax1, ax2 = axes[-1]
    span = []
    for c, key in enumerate(q):
        ax0.plot(ta[::ka], s["nu_all"][key][::ka], lw=0.5, color=f"C{c}", label=nm.QOI[key][1])
        st, stat = s["mser"][key]
        if stat.size:
            ax1.plot(st, stat, color=f"C{c}", lw=0.9, label=nm.QOI[key][1])
            ax1.plot(st[np.argmin(stat)], stat.min(), "v", color=f"C{c}", ms=7)
            span += [st[0], st[-1]]
    for ax in (ax0, ax1):
        ax.axvline(res["t0"], color="0.3", ls="--", lw=0.8, label="window start")
        ax.axvline(res["t0_mser"], color="C3", ls=":", lw=1, label="MSER-5")
        ax.set_xlabel(r"$t$")
    if span:   # MSER-5 only tries starts in the first half of the record
        pad = 0.02 * (max(span) - min(span))
        ax1.set_xlim(min(span) - pad, max(span) + pad)
    ax0.set_ylabel("$Nu$, whole run")
    ax0.legend(fontsize=8)
    ax1.set_yscale("log")
    ax1.set_ylabel("MSER-5 statistic (minimum: start)")
    ax1.legend(fontsize=8)
    t0s, m, m_ref, sd = s["t0_scan"]
    ax2.fill_between(t0s, m_ref - 2 * sd, m_ref + 2 * sd, alpha=0.25, lw=0,
                     label="±2 SE of the difference")
    ax2.axhline(m_ref, color="0.3", lw=0.8, label="mean from the window start")
    ax2.plot(t0s, m, ".-")
    ax2.axvline(res["t0"], color="0.3", ls="--", lw=0.8)
    ax2.axvline(res["t0_mser"], color="C3", ls=":", lw=1)
    ax2.set_xlabel(r"window start $t_0$")
    ax2.set_ylabel(r"mean $Nu$ (via $\langle wT\rangle$) over $[t_0, t_1]$")
    ax2.set_title("inside the band right of the window start (a brief excursion is normal)", fontsize=9)
    ax2.legend(fontsize=8)
    return fig


def resources_figure(run: Path):
    """``resources.pdf``: core-hours against simulated time, and speed per job.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    matplotlib.figure.Figure or None
        None if the run has no job log.
    """
    import matplotlib.pyplot as plt

    num = lambda v: float(v) if v not in (None, "") else np.nan
    rows = [r for r in jobs.read(run) if r.get("t_end")]
    if not rows:
        return None
    rows.sort(key=lambda r: num(r["t_start"]))
    t1 = np.array([num(r["t_end"]) for r in rows])
    t0 = np.array([num(r["t_start"]) for r in rows])
    ch = np.array([num(r.get("core_hours")) for r in rows])
    wall = np.array([num(r.get("wall_s")) for r in rows]) / 3600
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 4.2), layout="constrained")
    a.step(np.r_[t0[0], t1], np.r_[0, np.nancumsum(ch)], where="post")
    a.set_xlabel("simulated time $t$")
    a.set_ylabel("core-hours, cumulative")
    a.set_title(f"{np.nansum(ch):.0f} core-hours over {len(rows)} jobs", fontsize=10)
    b.bar(range(len(rows)), (t1 - t0) / wall, color="C0")
    b.set_xticks(range(len(rows)), [r.get("job_id", "") for r in rows], rotation=60, fontsize=7)
    b.set_ylabel("simulated time per wall-hour")
    return fig


def write(run: Path, res: dict | None = None, series: dict | None = None, prof: dict | None = None,
          resol: tuple | None = None, plots: bool = True) -> str:
    """Write the three reports of one run.

    Parameters
    ----------
    run : pathlib.Path
        Run directory with ``outputs/nusselt.json``.
    res, series : dict, optional
        Outputs of :func:`rbc.analysis.nusselt.compute`; recomputed over the window in
        ``nusselt.json`` if not given (and needed for the PDFs).
    prof : dict, optional
        Output of :func:`rbc.analysis.profiles.compute` (for the profile page); the
        numbers come from ``profiles.json``.
    resol : tuple, optional
        ``(summary, spec, window)`` from :func:`rbc.analysis.resolution.compute`, for its
        pages; recomputed if missing and there are spectra.
    plots : bool, optional
        Also write the PDFs.

    Returns
    -------
    str
        The verdict.
    """
    run = Path(run)
    out = run / "outputs"
    res = res or _read(out / "nusselt.json")
    if not res:
        raise FileNotFoundError(f"{out / 'nusselt.json'} is missing: run the analysis first")
    pj, rs = _read(out / "profiles.json"), _read(out / "resolution.json")
    checks = health(run, res)
    if pj and "z_span" in pj:
        from rbc.analysis.profiles import z_span_ok
        lo, hi = pj["z_file"]
        checks.append((z_span_ok(pj), f"profile z grid: file range [{lo:.4g}, {hi:.4g}], span {pj['z_span']:.5f} "
                                      f"(unit height: {pj['z_span_expected']:.5f})"))
    if pj and "T_form" in pj:
        forms = f"T stored as {pj['T_form']}" + (f", T² as {pj['T_sq_form']}" if pj.get("T_sq_form") else "")
        checks.append(("unknown" not in forms, f"profile temperature: {forms}"))
    if pj:
        missing = [k for k in ("delta_T", "delta_u", "delta_u_slope")
                   if pj.get(k) is None or not np.isfinite(pj[k])]
        if missing:
            checks.append((False, f"boundary layers: {', '.join(missing)} not defined"
                                  + ("" if "uh_peak" in pj else " (no horizontal velocity profile)")))
    verd = verdict(res, checks)
    (out / "observables.txt").write_text("\n".join(observables_text(run, res, pj, verd)) + "\n")
    (out / "integrity.txt").write_text("\n".join(integrity_text(run, res, pj, rs, checks, verd)) + "\n")
    (out / "resources.txt").write_text("\n".join(resources_text(run)) + "\n")
    if plots:
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        from rbc import style
        from rbc.analysis import profiles, resolution

        style.use("diag")
        if series is None:
            res, series = nm.compute(run, res["t0"], res["t1"])
        fig = observables_figure(res, series)
        fig.savefig(out / "observables.pdf")
        plt.close(fig)
        figs = [convergence_figure(res, series)]
        if prof is None and pj and profiles.source(run):
            try:
                prof = profiles.compute(run, pj["t0"], pj["t1"])
            except (FileNotFoundError, KeyError, ValueError):
                prof = None
        if prof is not None:
            figs.append(profiles.figure(prof))
            bl = profiles.bl_figure(prof)
            if bl is not None:
                figs.append(bl)
        if resol is None and rs and (run / "spectra").exists():
            resol = resolution.compute(run, res["t0"])
        if resol is not None:
            figs += resolution.figures(*resol)
        with PdfPages(out / "integrity.pdf") as pdf:
            for f in figs:
                pdf.savefig(f)
                plt.close(f)
        fig = resources_figure(run)
        if fig is not None:
            fig.savefig(out / "resources.pdf")
            plt.close(fig)
    if res.get("format") != "v2":   # a v2 run's info.txt is the old scripts' record: keep it
        for name in OBSOLETE:
            (out / name).unlink(missing_ok=True)
    return verd


def get_parser() -> argparse.ArgumentParser:
    """Command-line options.

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.analysis.report",
                                description="Write a run's observables, integrity and resources reports.")
    p.add_argument("run", type=Path, help="run directory (with outputs/nusselt.json)")
    p.add_argument("--no-plot", action="store_true", help="text reports only")
    return p


def main(argv=None) -> None:
    """Write the reports of one run from its JSONs.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    print(f"{a.run}: {write(a.run.resolve(), plots=not a.no_plot)}")


if __name__ == "__main__":
    main()
