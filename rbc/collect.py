"""Collect every run's results into ``results.csv`` at the top of the run tree (one row
per run directory).

    python -m rbc.collect [ROOT] [--recalculate] [--t0 T] [--jobs N] [--no-plots]

ROOT defaults to :data:`rbc.cases.RUN_ROOT` (``$RBC_RUNS``, else
``$SCRATCH/ollie_rb_data/3d``), and the table goes to ``ROOT/results.csv`` unless ``--out``
says otherwise. ROOT can be any copy of the run tree.

Runs are the folders ``ra*/pr*/<label>`` whose label follows the naming convention
(:func:`rbc.naming.conforming`) and that have an ``analysis/`` folder. Everything else in
the tree, and every run matching ``--exclude``, is listed at the end of the log with the
reason, together with the runs whose analysis failed: nothing is left out silently.

Each run's ``outputs/`` is brought up to date by :func:`rbc.analysis.pipeline.process`
(only the steps whose output is older than the data, unless ``--recalculate``; the
averaging window starts at AVG_TIME from the run's ``params.conf`` unless ``--t0`` is
given), one process per run. Then every parameter folder with two or more runs is
compared (:mod:`rbc.analysis.variants`, ``<Ra>/<Pr>/outputs/variants.*``) and the
systematic bounds are added to the rows: ``B_res``, ``B_dt``, ``B_sys`` and ``Nu_sys`` (the
bound the figures draw, equal to ``B_sys``) where measured, nothing where not. Last, the
resolution studies set the resolution criteria (:mod:`rbc.analysis.criteria`,
``ROOT/criteria.txt``) and every row gets ``crit_*`` columns with its margin to them.
``results.parquet`` (same table, column types preserved) is written too when pyarrow is
available.

Next to it, ``results_running.csv`` (and ``.parquet``) is the same table with every row's
``status`` set to ``finished`` and the status from ``cases.csv`` kept as ``cases_status``
(:func:`running_table`). The figures normally use only points whose ``cases.csv`` status is
``finished``; given this table (``--results results_running.csv``) they draw and fit every
point with its current values, to show what they will look like once every run is done.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from rbc import cases as rc, io
from rbc.analysis import criteria

#: Identities whose diagnostics enter the convergence columns (as in rbc.analysis.nusselt).
NU_KEYS = ("avg_wT", "avg_grad_T_sq")
#: Scalars of resolution.json copied to the row (besides the per-direction decades).
RES_KEYS = ("D_run", "D_run_at", "D_run_se", "screen", "eta", "eta_T", "dx", "dy", "dz", "dz_wall")
RES_PREFIXES = tuple(f"{k}_{f}_{d}" for k in ("D", "Dse", "Dk2", "pileup") for f in ("vel", "temp")
                     for d in ("x", "y", "z", "meanz")) + ("kmax_eta",)
#: Columns of variants.json copied to the rows.
VAR_KEYS = ("B_res", "B_res_vs", "B_dt", "B_dt_vs", "B_code", "B_code_vs", "B_sys")


def find_runs(root: Path, exclude: str) -> tuple[list[Path], list[tuple[str, str]]]:
    """Every run directory below ``root``, and what was left out.

    Parameters
    ----------
    root : pathlib.Path
        Top of the run tree.
    exclude : str
        Regular expression; runs whose path relative to ``root`` matches are skipped.

    Returns
    -------
    runs : list of pathlib.Path
        Sorted run directories: conforming labels with an ``analysis/`` folder that holds
        at least one write.
    skipped : list of tuple of str
        ``(path relative to root, reason)`` for everything else in the tree.
    """
    from rbc.archive import scan

    pat = re.compile(exclude) if exclude else None
    found, skipped = scan(root)
    runs = []
    for run in found:
        rel = run.relative_to(root).as_posix()
        if pat and pat.search(rel):
            skipped.append((rel, f"matches --exclude {exclude!r}"))
        elif not (run / "analysis").is_dir():
            skipped.append((rel, "no analysis/ folder"))
        elif not io.has_writes(run / "analysis"):
            skipped.append((rel, "analysis/ has no writes"))
        else:
            runs.append(run)
    return sorted(runs), sorted(skipped)


def process_run(run: Path, recalc: bool, t0, plots: bool) -> tuple[dict | None, str]:
    """Bring one run's ``outputs/`` up to date and return its row.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    recalc : bool
        Recompute even if the outputs are newer than the data.
    t0 : float, "auto" or None
        Averaging start; None means the run's AVG_TIME.
    plots : bool
        Also write the figures.

    Returns
    -------
    row : dict or None
        The ``results.csv`` row, or None if the run failed.
    message : str
        One line for the log (or a traceback).
    """
    from rbc.analysis.pipeline import safe_process

    ok, msg = safe_process(run, recalc, t0, plots)
    if not ok:
        return None, msg
    try:
        return row(run), msg
    except Exception:
        return None, f"FAILED {run} (row)\n{traceback.format_exc(limit=3)}"


def origin(run: Path) -> str:
    """The cluster a run belongs to: ``origin.txt``, else its last job's cluster.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    str
        Cluster name, or ``""`` if unknown.
    """
    from rbc import jobs

    p = run / "origin.txt"
    if p.exists():
        return p.read_text().strip()
    rows = [r for r in jobs.read(run) if r.get("cluster")]
    return rows[-1]["cluster"] if rows else ""


def _read(p: Path) -> dict:
    """A JSON file as a dict ({} if missing)."""
    return json.loads(p.read_text()) if p.exists() else {}


def row(run: Path) -> dict:
    """The ``results.csv`` row of one run, from its ``outputs/*.json`` and history.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    dict
        See the "results.csv columns" table in the documentation.
    """
    from rbc import resources

    p = rc.parse_run_path(run)
    o = run / "outputs"
    nu, pr, sp = _read(o / "nusselt.json"), _read(o / "profiles.json"), _read(o / "spectra.json")
    rs = _read(o / "resolution.json")
    cfg = rc.run_config(run)
    r = dict(origin=origin(run), path=str(run), dim=p["dim"], log_ra=p["log_ra"], log_pr=p["log_pr"],
             label=p["label"], nz=cfg["nz"] or p["nz"], nx=sp.get("Nx") or cfg["nx"],
             stepper=cfg["stepper"], cfl_safety=cfg["safety"], variant=cfg["variant"], code=cfg["code"],
             config_mismatch="; ".join(cfg["mismatch"]))
    if nu:
        q = [k for k in nu.get("convergence_qoi", NU_KEYS) if k in nu]
        r.update(t0=nu["t0"], t1=nu["t1"], T_avg=nu["T_avg"], n_samples=nu["n_samples"],
                 Nu=nu["Nu"], Nu_se=nu["Nu_se"], Nu_gradT=nu.get("avg_grad_T_sq", {}).get("Nu", np.nan),
                 Nu_vort=nu.get("avg_vorticity_sq", {}).get("Nu", np.nan),
                 vort_diff_pct=nu.get("vort_diff_pct", np.nan),
                 section_spread_pct=max(nu[k]["spread_pct"] for k in q),
                 qoi_spread_pct=nu["qoi_spread_pct"], converged=nu["converged"])
        if "se_tau" in nu["avg_wT"]:
            w = nu["avg_wT"]
            r.update(Nu_se_tau=w["se_tau"], tau_int=w["tau_int"], n_eff=w["n_eff"],
                     p_sections=min(nu[k]["p_sections"] for k in q),
                     drift_z=max((nu[k]["drift_z"] for k in q), key=abs),
                     t0_mser=nu.get("t0_mser"), converged_stat=nu.get("converged_stat"))
        if "plates" in nu:
            r.update(Nu_plates=0.5 * (nu["plates"]["Nu_bot"] + nu["plates"]["Nu_top"]),
                     plate_imbalance_z=nu["plates"]["imbalance_z"])
        if "Re" in nu:
            r.update(Re=nu["Re"]["Re"], Re_se=nu["Re"]["se"])
    for k in ("delta_T", "delta_T_rms", "delta_u", "delta_u_slope", "n_delta_T", "n_delta_T_rms",
              "n_delta_u", "n_delta_u_slope", "Nu_flux_spread_pct", "Re_rms", "uh_peak", "u_wall_slope"):
        if k in pr:
            r[k] = pr[k]
    r.update({k: v for k, v in sp.items() if k.startswith(("D_", "Dmin_"))})
    r.update({k: v for k, v in rs.items() if k in RES_KEYS or k.startswith(RES_PREFIXES)})
    hist = resources.summary(run)
    for k in ("nx", "ny", "nz"):
        if hist.get(k):
            r[k] = hist.pop(k)
        hist.pop(k, None)
    r.update(hist)
    r["Lx"], r["Ly"] = criteria.box(run)
    if nu:
        r.update(criteria.scales(p["dim"], nu.get("Ra", 10.0 ** p["log_ra"]), nu.get("Pr", 10.0 ** p["log_pr"]),
                                 nu["Nu"], r["nz"], r["nx"] or 2 * r["nz"], r["Lx"], r["Ly"]))
    return r


def add_variants(df: pd.DataFrame, plots: bool) -> pd.DataFrame:
    """Compare the runs of every parameter folder and add their systematic bounds.

    Parameters
    ----------
    df : pandas.DataFrame
        Rows of every run.
    plots : bool
        Also write ``variants.pdf``.

    Returns
    -------
    pandas.DataFrame
        Copy with the columns :data:`VAR_KEYS` (NaN or empty where not measured).
    """
    from rbc.analysis import variants

    df = df.copy()
    for k in VAR_KEYS:
        df[k] = "" if k.endswith("_vs") else np.nan
    if df.empty:
        return df
    for param_dir in sorted({str(Path(p).parent) for p in df["path"]}):
        try:
            rec = variants.run(param_dir, plots=plots)
        except Exception:
            print(f"  FAILED variants {param_dir}\n{traceback.format_exc(limit=3)}")
            continue
        if rec is None:
            continue
        print(f"  {param_dir}: variants")
        for lab, v in rec["runs"].items():
            i = df.index[df["path"] == str(Path(param_dir) / lab)]
            for k in VAR_KEYS:
                if v.get(k) is not None:
                    df.loc[i, k] = v[k]
    return df


def sys_bounds(df: pd.DataFrame) -> pd.DataFrame:
    """``Nu_sys``, the systematic bound the figures draw: ``B_sys`` where measured.

    Parameters
    ----------
    df : pandas.DataFrame
        Rows.

    Returns
    -------
    pandas.DataFrame
        Copy with ``Nu_sys`` (NaN where no bound was measured or inherited).
    """
    return df.assign(Nu_sys=df["B_sys"] if "B_sys" in df else np.nan)


def mark_production(df: pd.DataFrame, cases: pd.DataFrame | None) -> pd.DataFrame:
    """Flag one production run per (dim, Ra, Pr).

    Only baseline runs (no timestepper, safety or ``_v2`` suffix in the label) are
    candidates unless a point has none, so a Dedalus v2 run is used only where it is the
    only data. The run with the ``nz`` pinned in ``cases.csv`` wins; else
    the finest (``nz``, then ``nx``) converged run (``converged_stat``,
    :func:`rbc.cases.is_converged`); else the finest run.

    Parameters
    ----------
    df : pandas.DataFrame
        All rows.
    cases : pandas.DataFrame or None
        ``cases.csv`` as loaded by :func:`rbc.cases.load_cases`.

    Returns
    -------
    pandas.DataFrame
        Copy of ``df`` with a boolean ``production`` column.
    """
    df = df.copy()
    df["production"] = False
    pinned = {}
    if cases is not None and "nz" in cases:
        for _, c in cases.dropna(subset=["nz"]).iterrows():
            pinned[(c["dim"], c["log_ra"], c["log_pr"])] = int(c["nz"])
    variant = df["variant"].fillna("").astype(str) if "variant" in df else pd.Series("", index=df.index)
    for key, g in df.groupby(["dim", "log_ra", "log_pr"]):
        base = g[variant[g.index] == ""]
        g = base if len(base) else g
        if key in pinned and (g["nz"] == pinned[key]).any():
            idx = g.index[g["nz"] == pinned[key]][0]
        else:
            ok = g[g.apply(rc.is_converged, axis=1)] if len(g) else g
            idx = (ok if len(ok) else g).sort_values(["nz", "nx"]).index[-1]
        df.loc[idx, "production"] = True
    return df


def report(df: pd.DataFrame, cases: pd.DataFrame) -> None:
    """Print disagreements between ``cases.csv`` and the collected results.

    Statuses that disagree with convergence (``converged_stat``), points with results but
    no row in ``cases.csv`` (with lines to paste, :func:`rbc.cases.missing_rows`), and runs
    that pass ``converged_stat`` but fail the thirds-within-1% check.

    Parameters
    ----------
    df : pandas.DataFrame
        Collected rows with the ``production`` flag.
    cases : pandas.DataFrame
        The registry.
    """
    one = df["converged"].map(lambda v: str(v).lower() == "false") if "converged" in df else pd.Series(False, index=df.index)
    split = df[df.apply(rc.is_converged, axis=1) & one]
    if len(split):
        print("  converged_stat passes but the thirds-within-1% check fails: "
              + ", ".join(f"{r['log_ra']:g},{r['log_pr']:g}/{r['label']}" for _, r in split.iterrows()))
    miss = rc.missing_rows(df, cases)
    if miss:
        print("  results but no row in cases.csv (paste into data/cases.csv, then adjust):")
        for m in miss:
            print(f"    {m}")
    prod = df[df["production"]]
    have = set(zip(prod["dim"], prod["log_ra"], prod["log_pr"]))
    for _, c in cases[cases["dim"].isin(df["dim"].unique())].iterrows():
        key = (c["dim"], c["log_ra"], c["log_pr"])
        if c["status"] == "finished" and key not in have:
            print(f"  cases.csv says finished but no results: {key}")
        if c["status"] != "finished" and key in have:
            r = prod[(prod["dim"] == key[0]) & (prod["log_ra"] == key[1]) & (prod["log_pr"] == key[2])].iloc[0]
            if rc.is_converged(r):
                print(f"  converged results but cases.csv says {c['status']}: {key}")


def write_tables(df: pd.DataFrame, out: Path) -> list[Path]:
    """Write ``results.csv`` and, if pyarrow is importable, ``results.parquet``.

    Parameters
    ----------
    df : pandas.DataFrame
        The table.
    out : pathlib.Path
        Path of the CSV; the Parquet file goes next to it.

    Returns
    -------
    list of pathlib.Path
        Files written.
    """
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False, float_format="%.10g")
    written = [out]
    try:
        import pyarrow  # noqa: F401
    except ImportError:
        return written
    df.to_parquet(out.with_suffix(".parquet"), index=False)
    written.append(out.with_suffix(".parquet"))
    return written


def running_table(df: pd.DataFrame, cases: pd.DataFrame | None) -> pd.DataFrame:
    """``results_running.csv``: every row counted as finished.

    Parameters
    ----------
    df : pandas.DataFrame
        The ``results.csv`` table.
    cases : pandas.DataFrame or None
        ``cases.csv`` as loaded by :func:`rbc.cases.load_cases`.

    Returns
    -------
    pandas.DataFrame
        Copy of ``df`` with ``status`` = ``finished`` for every row (which
        :func:`rbc.cases.load_results` keeps instead of joining the one from
        ``cases.csv``) and ``cases_status``: the status in ``cases.csv`` (``finished``,
        ``running`` or ``planned``), or ``not in cases.csv``.
    """
    out = df.copy()
    if cases is not None:
        out = out.merge(cases[["dim", "log_ra", "log_pr", "status"]].rename(columns={"status": "cases_status"}),
                        on=["dim", "log_ra", "log_pr"], how="left")
    else:
        out["cases_status"] = np.nan
    out["cases_status"] = out["cases_status"].fillna("not in cases.csv")
    out["status"] = "finished"
    return out


def _t0_arg(v: str):
    """argparse type: a number or ``"auto"``."""
    return v if v == "auto" else float(v)


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    ap = argparse.ArgumentParser(prog="python -m rbc.collect",
                                 description="Collect run results into results.csv.")
    ap.add_argument("root", type=Path, nargs="?", default=None,
                    help="top of the run tree (default: $RBC_RUNS or $SCRATCH/ollie_rb_data/3d)")
    ap.add_argument("--recalculate", action="store_true", help="redo every run's analysis")
    ap.add_argument("--t0", type=_t0_arg, help="averaging start for every run (number or 'auto')")
    ap.add_argument("--jobs", type=int, default=min(32, os.cpu_count() or 1), help="parallel processes")
    ap.add_argument("--no-plots", action="store_true", help="skip the per-run diagnostic PDFs")
    ap.add_argument("--exclude", default=r"(_old|test)", help="regex of run paths to skip")
    ap.add_argument("--out", type=Path, help="output CSV (default: ROOT/results.csv)")
    return ap


def main(argv=None) -> None:
    """Collect every run under the root and write the results tables.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    root = (a.root or rc.RUN_ROOT).resolve()
    out = a.out or root / "results.csv"
    runs, skipped = find_runs(root, a.exclude)
    print(f"{len(runs)} runs under {root}, {a.jobs} workers")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    rows, failed = [], []
    with ProcessPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        futs = {ex.submit(process_run, r, a.recalculate, a.t0, not a.no_plots): r for r in runs}
        for f in as_completed(futs):
            r, msg = f.result()
            print(" ", msg)
            if r is None:
                failed.append(futs[f].relative_to(root).as_posix())
            else:
                rows.append(r)
    new = add_variants(pd.DataFrame(rows), not a.no_plots)
    cases = rc.load_cases() if rc.CASES_CSV.exists() else None
    new = mark_production(new, cases)
    new = sys_bounds(new).sort_values(["dim", "log_ra", "log_pr", "nz"]).reset_index(drop=True)
    if len(new):
        new = criteria.run(new, out.parent, cases if cases is not None else rc.load_cases(rc.CASES_CSV))
    for p in write_tables(new, out) + write_tables(running_table(new, cases), out.with_name(f"{out.stem}_running.csv")):
        print(f"wrote {len(new)} rows to {p}")
    if cases is not None:
        report(new, cases)
    if failed:
        print(f"\nFAILED ({len(failed)}): analysis raised an error (traceback above); not in results.csv")
        for p in sorted(failed):
            print(f"  {p}")
    if skipped:
        print(f"\nSKIPPED ({len(skipped)}): not analysed")
        for p, why in skipped:
            print(f"  {p}: {why}")


if __name__ == "__main__":
    main()