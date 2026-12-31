"""Task 2: effective analyticity widths from the existing spectra (hypothesis H-A).

For each run, the time-mean spectra after the averaging start (``t0`` of
``outputs/nusselt.json``; the second half of the spectra if there is none) are fitted by
:mod:`.tails`:

* velocity and temperature perturbation, x and y (Fourier): d, in units of H;
* velocity and temperature perturbation, z (Chebyshev, summed over k_x, k_y): ln rho;
* temperature, horizontal-mean profile (``mean_E_nz``): ln rho of the mean boundary layer.

The spectra are summed over the whole volume, so a horizontal d is that of the narrowest
feature anywhere, and one ln rho fixes a Bernstein ellipse, not a height. Snapshot-derived
spectra (``snapshots/snapshots_s*_spectra.h5``) are read when a run has no in-run spectra
(:func:`rbc.spectra.core.spectra_files`); they use the same definitions. Spectra written by
the earlier script (Gauss–Lobatto heights, Nyquist kept) are not read.

Quality checks, applied automatically; a field-direction fails if any is false:

``n_fit >= 8``
    enough modes in the fit.
``pileup <= 0.1``
    decades; above this the fit already stops before the last modes, and the run is flagged.
``range_sens <= 0.15``
    |rate(upper 1/8) - rate(upper 1/2)| / rate(upper 1/4). A pure exponential gives 0;
    a pure power law E ~ k^-a gives local rate ~ a / (2k), so rates in proportion
    1/k_mid = 16/15, 8/7, 4/3 (k_mid = 15/16, 7/8, 3/4 of k_max) and
    range_sens = (4/3 - 16/15) / (8/7) = 0.233. The threshold sits between the two; the
    synthetic tests give 0.000 to 0.025.
``rms <= 0.2``
    residual RMS of the main fit, decades.
``xy_diff <= 5%``
    for the horizontal pair, |d_x - d_y| / mean (Γ = 2 is square, so they agree on average).

Every run that fails, or cannot be read, is listed with the reason; none is inspected by hand.

Possible later additions (not done here): spectra per height saved by the simulation would
give d(z) directly; snapshots give it for the few runs that have them, but their formats
vary between versions; the earlier script's spectra could be converted for x and y only.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from rbc.spectra import core as cs
from rbc.spectra.cumulative import select_window
from . import common, data, tails

#: Quality thresholds (see the module docstring).
QC = dict(n_fit=tails.MIN_MODES, pileup=tails.PILEUP_MAX, range_sens=0.15, rms=0.2, xy_diff_pct=5.0)
#: (field, direction) -> (spectrum key, mode key).
SERIES = {("vel", "x"): ("E_kx", "kx"), ("vel", "y"): ("E_ky", "ky"), ("vel", "z"): ("E_nz", "nz"),
          ("temp", "x"): ("E_kx", "kx"), ("temp", "y"): ("E_ky", "ky"), ("temp", "z"): ("E_nz", "nz"),
          ("temp", "meanz"): ("mean_E_nz", "nz")}


def window(run, t0=None):
    """Load a run's spectra in its averaging window.

    Parameters
    ----------
    run : pathlib.Path
        Run folder.
    t0 : float, optional
        Window start; default ``t0`` of nusselt.json, else the middle of the spectra.

    Returns
    -------
    tuple
        ``(time, modes, data, attrs, t0_source)``.
    """
    files = cs.spectra_files(run, "auto")
    time, modes, dat, attrs = cs.load_spectra(files)
    src = "nusselt.json"
    if t0 is None or not np.isfinite(t0):
        t0 = 0.5 * (time[0] + time[-1])
        src = "second half of the spectra"
    time, dat = select_window(time, dat, t0, 0.0)
    return time, modes, dat, attrs, src


def fit_run(run, t0=None) -> dict:
    """Tail fits of every field and direction of one run, with the quality checks.

    Parameters
    ----------
    run : pathlib.Path
        Run folder.
    t0 : float, optional
        Window start (see :func:`window`).

    Returns
    -------
    dict
        Flat record: ``Nx``, ``Ny``, ``Nz``, ``Lx``, ``Ly``, ``t_first``, ``t_last``,
        ``n_writes``, ``t0_source``; per series ``<f>_<d>_rate`` (d for x, y; ln rho for z,
        meanz), ``_rate_p``, ``_p``, ``_med_t``, ``_p05_t``, ``_p95_t`` (per-write rates),
        ``_range_sens``, ``_rms``, ``_pileup``, ``_n_fit``, ``_n_lo``, ``_n_hi``, ``_qc``,
        ``_why``; per field ``<f>_h`` (mean of x and y d), ``<f>_h_qc``, ``<f>_xy_diff_pct``;
        amplitude decades at the run's own grid ``DA_<f>_h``, ``DA_<f>_z``.
    """
    time, modes, dat, attrs, src = window(run, t0)
    Lx, Ly = float(attrs.get("Lx", 2.0)), float(attrs.get("Ly", 2.0))
    Nx, Ny, Nz = (int(attrs.get(k, 0)) for k in ("Nx", "Ny", "Nz"))
    rec = dict(Nx=Nx, Ny=Ny, Nz=Nz, Lx=Lx, Ly=Ly, t_first=float(time[0]), t_last=float(time[-1]),
               n_writes=int(time.size), t0_source=src)
    for (fld, d), (key, mk) in SERIES.items():
        n = np.asarray(modes[mk], float)
        E_t = np.asarray(dat[fld][key], float)
        scale = 2 * np.pi / (Lx if d == "x" else Ly) if d in ("x", "y") else 1.0
        fit = tails.fit_tail(n, cs.time_average(time, E_t), scale)
        wr = tails.fit_writes(n, E_t, scale, fit["idx"])
        k = f"{fld}_{d}"
        why = []
        if not fit["ok"] or fit["n_fit"] < QC["n_fit"]:
            why.append(f"n_fit {fit['n_fit']}")
        if fit["pileup"] > QC["pileup"]:
            why.append(f"pile-up {fit['pileup']:.2f}")
        if not (fit["range_sens"] <= QC["range_sens"]):
            why.append(f"range_sens {common.fmt(fit['range_sens'], '.2f')}")
        if not (fit["rms"] <= QC["rms"]):
            why.append(f"rms {common.fmt(fit['rms'], '.2f')}")
        rec.update({f"{k}_rate": fit["rate"], f"{k}_rate_p": fit["rate_p"], f"{k}_p": fit["p"],
                    f"{k}_med_t": float(np.nanmedian(wr)) if np.isfinite(wr).any() else np.nan,
                    f"{k}_p05_t": float(np.nanpercentile(wr, 5)) if np.isfinite(wr).any() else np.nan,
                    f"{k}_p95_t": float(np.nanpercentile(wr, 95)) if np.isfinite(wr).any() else np.nan,
                    f"{k}_range_sens": fit["range_sens"], f"{k}_rms": fit["rms"], f"{k}_pileup": fit["pileup"],
                    f"{k}_n_fit": fit["n_fit"], f"{k}_n_lo": fit["n_lo"], f"{k}_n_hi": fit["n_hi"],
                    f"{k}_qc": not why, f"{k}_why": "; ".join(why)})
    for fld in ("vel", "temp"):
        dx, dy = rec[f"{fld}_x_rate"], rec[f"{fld}_y_rate"]
        diff = 100 * abs(dx - dy) / (0.5 * (dx + dy))
        rec[f"{fld}_h"] = 0.5 * (dx + dy)
        rec[f"{fld}_xy_diff_pct"] = diff
        why = [f"{d}: {rec[f'{fld}_{d}_why']}" for d in ("x", "y") if rec[f"{fld}_{d}_why"]]
        if not (diff <= QC["xy_diff_pct"]):
            why.append(f"x-y differ {common.fmt(diff, '.1f')}%")
        rec[f"{fld}_h_qc"] = not why
        rec[f"{fld}_h_why"] = "; ".join(why)
        rec[f"DA_{fld}_h"] = float(tails.decades_fourier(rec[f"{fld}_h"], Nx, Lx))
        rec[f"DA_{fld}_z"] = float(tails.decades_cheb(rec[f"{fld}_z_rate"], Nz))
    rec["DA_temp_meanz"] = float(tails.decades_cheb(rec["temp_meanz_rate"], Nz))
    return rec


def fit_many(rows: pd.DataFrame, root, what: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """:func:`fit_run` for many runs; failures go to an exclusion table.

    Parameters
    ----------
    rows : pandas.DataFrame
        Rows with ``log_ra``, ``log_pr``, ``label`` and ``path`` (results rows or study runs).
    root : pathlib.Path
        Run tree.
    what : str
        Name of the set, for the progress line.

    Returns
    -------
    fits : pandas.DataFrame
        One row per run read (identity columns plus :func:`fit_run`).
    excluded : pandas.DataFrame
        ``log_ra``, ``log_pr``, ``label``, ``reason`` for runs that could not be read.
    """
    out, bad = [], []
    for i, (_, r) in enumerate(rows.iterrows()):
        d = data.run_dir(r, root)
        t0 = data.read_json(d / "outputs" / "nusselt.json").get("t0", np.nan)
        ident = dict(log_ra=r["log_ra"], log_pr=r["log_pr"], label=r["label"], path=str(d))
        print(f"  [{what} {i + 1}/{len(rows)}] {d}", flush=True)
        try:
            out.append({**ident, **fit_run(d, t0)})
        except Exception as e:                      # one bad run must not stop the rest
            bad.append({**ident, "reason": f"{type(e).__name__}: {e}"})
    return pd.DataFrame(out), pd.DataFrame(bad, columns=["log_ra", "log_pr", "label", "path", "reason"])


def run(runs: pd.DataFrame, prod: pd.DataFrame | None, root, plot: bool = True) -> dict:
    """Fit every study run (and, if given, every production run); write ``out/widths*``.

    Parameters
    ----------
    runs : pandas.DataFrame
        Study runs (:func:`.data.study_runs`).
    prod : pandas.DataFrame or None
        Production rows for the all-points comparison (None to skip it).
    root : pathlib.Path
        Run tree.
    plot : bool, optional
        Write the spectra figure of the study references.

    Returns
    -------
    dict
        ``study`` and ``prod`` fit tables, ``excluded`` tables.
    """
    sf, sx = fit_many(runs, root, "study runs")
    res = dict(study=sf, study_excluded=sx)
    common.write_csv("widths_study", sf)
    if prod is not None:
        pf, px = fit_many(prod, root, "production runs")
        res.update(prod=pf, prod_excluded=px)
        common.write_csv("widths_production", pf)
    L = ["R9 task 2: tail fits (testing/r9_forgiveness/widths.py)", "",
         f"Rule: upper {tails.FRACTION:g} of the modes up to the cutoff, p = 0; quality thresholds {QC}",
         "d in units of H (Fourier, x and y averaged as h); ln rho per Chebyshev degree; DA = amplitude decades "
         "available at the run's own cutoff (energy decades are twice these).", ""]
    for name in ("study", "prod"):
        if name not in res:
            continue
        f, x = res[name], res[f"{name}_excluded"]
        L.append(f"{'Study runs' if name == 'study' else 'Production runs'}: {len(f)} read, {len(x)} unreadable")
        for _, r in x.iterrows():
            L.append(f"  unreadable ({r['log_ra']:g}, {r['log_pr']:g}) {r['label']}: {r['reason']}")
        if len(f):
            L.append(f"  {'point':<12}{'label':<20}{'d_vel_h':>9}{'d_temp_h':>9}{'lnρ_vel':>9}{'lnρ_temp':>9}"
                     f"{'lnρ_mean':>9}{'DA_vh':>7}{'DA_vz':>7}  failed checks")
            for _, r in f.sort_values(["log_ra", "log_pr", "label"]).iterrows():
                fails = [f"{k}: {r[f'{k}_why']}" for k in ("vel_h", "temp_h", "vel_z", "temp_z", "temp_meanz")
                         if r[f"{k}_why"]]
                L.append(f"  ({r['log_ra']:g}, {r['log_pr']:g}){'':<3}{r['label']:<20}{common.fmt(r['vel_h'], '.4g'):>9}"
                         f"{common.fmt(r['temp_h'], '.4g'):>9}{common.fmt(r['vel_z_rate'], '.4g'):>9}"
                         f"{common.fmt(r['temp_z_rate'], '.4g'):>9}{common.fmt(r['temp_meanz_rate'], '.4g'):>9}"
                         f"{common.fmt(r['DA_vel_h'], '.2f'):>7}{common.fmt(r['DA_vel_z'], '.2f'):>7}  "
                         + (" | ".join(fails) or "none"))
        L.append("")
    common.write_text("widths", L)
    if plot and len(sf):
        _plot(runs, root)
    return res


def _plot(runs: pd.DataFrame, root) -> None:
    """Time-mean spectra of each study's reference run with the fitted ranges."""
    import matplotlib.pyplot as plt
    common.use_style()
    refs = runs[runs["is_ref"]].sort_values(["log_ra", "log_pr"], ascending=[True, False])
    cols = common.study_colours(zip(refs["log_ra"], refs["log_pr"]))
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
    for ax, ((fld, d), (key, mk)) in zip(axs.ravel(), [(s, SERIES[s]) for s in
                                                       (("vel", "x"), ("vel", "z"), ("temp", "meanz"),
                                                        ("temp", "x"), ("temp", "z"))]):
        for _, r in refs.iterrows():
            try:
                time, modes, dat, attrs, _ = window(r["path"], r.get("t0", np.nan))
            except Exception:
                continue
            n = np.asarray(modes[mk], float)
            E = cs.time_average(time, dat[fld][key])
            L = float(attrs.get("Lx", 2.0))
            fit = tails.fit_tail(n, E, 2 * np.pi / L if d in ("x", "y") else 1.0)
            c = cols[(r["log_ra"], r["log_pr"])]
            ax.semilogy(n / n[-1], E / E[1:].max(), color=c, lw=1,
                        label=f"({r['log_ra']:g}, {r['log_pr']:g}) {r['label']}")
            if len(fit["idx"]):
                ax.semilogy(n[fit["idx"]] / n[-1], E[fit["idx"]] / E[1:].max(), color=c, lw=3, alpha=0.5)
        ax.set_title(f"{fld}, {d}")
        ax.set_xlabel("mode / last mode")
    axs[0, 0].set_ylabel("E / peak")
    axs[1, 0].set_ylabel("E / peak")
    axs[1, 2].axis("off")
    axs[0, 0].legend(fontsize=7)
    common.save(fig, "widths_reference_spectra")
