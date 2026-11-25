"""All per-run analysis, in order, with the reports at the end.

Used by the post-processing job (``post_process`` in ``shell/workflow.sh``) and, for every
run of the tree, by :mod:`rbc.collect`. Usage::

    python -m rbc.analysis.pipeline RUN_DIR [--t0 T | --t0 auto] [--recalculate] [--no-plots]

Steps, each skipped if its output is newer than its data (unless ``--recalculate``):

1. ``outputs/nusselt.json`` (:mod:`rbc.analysis.nusselt`) over the window starting at
   ``--t0``, else at AVG_TIME from the run's ``params.conf`` (a time, or ``auto`` for
   MSER-5), else (no ``params.conf``, or no AVG_TIME in it) at the MSER-5 estimate. The
   request is recorded as ``t0_request``; a different request (an edited AVG_TIME), or a
   file without one (written before it was recorded), makes the step and all after it stale;
2. ``outputs/profiles.json`` and ``profiles.npz`` (:mod:`rbc.analysis.profiles`; from
   ``horizontal_analysis/``, or from ``analysis/`` for a Dedalus v2 run or an early v3 run
   that wrote its profiles there);
3. ``outputs/spectra.json`` and the cumulative spectra figures (:mod:`rbc.spectra.cumulative`);
4. ``outputs/resolution.json`` (:mod:`rbc.analysis.resolution`);
5. the reports ``observables``, ``integrity`` and ``resources`` (``.txt``, and ``.pdf``
   unless ``--no-plots``; :mod:`rbc.analysis.report`), whenever a step above ran or a
   report is missing;
6. with the reports, ``outputs/criteria.txt``: the run against the bars of the last
   ``criteria.json`` at the top of the tree (:func:`rbc.analysis.criteria.write_run`), its
   verdict as the last line of ``integrity.txt``. :mod:`rbc.collect` rewrites both with new bars.

Steps 2-4 use the window start that step 1 chose. A run without profiles in that window
keeps its Nu; only the boundary-layer numbers are left out. Steps 3 and 4 need spectra
files (:func:`rbc.spectra.core.spectra_files`: ``spectra/spectra_s*.h5``, or
``snapshots/snapshots_s*_spectra.h5`` recomputed from snapshots); a ``spectra/`` folder
holding only the old scripts' ``.npz`` files counts as none.
"""
from __future__ import annotations

import argparse
import json
import re
import traceback
from pathlib import Path

import numpy as np


def avg_time(run: Path) -> float | str:
    """Averaging start (AVG_TIME) from a run's ``params.conf``.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    float or str
        The value, or ``"auto"`` (MSER-5) if it says so or is not set.
    """
    conf = run / "params.conf"
    if conf.exists():
        m = re.search(r"^\s*export\s+AVG_TIME=([-+\w.]+)", conf.read_text(), re.M)
        if m:
            return "auto" if m.group(1) == "auto" else float(m.group(1))
    return "auto"


def stale(out: Path, data_dir: Path) -> bool:
    """True if ``out`` is missing or older than any ``.h5`` file in ``data_dir``.

    Parameters
    ----------
    out : pathlib.Path
        Output file.
    data_dir : pathlib.Path
        File-handler folder it is computed from.

    Returns
    -------
    bool
    """
    if not out.exists():
        return True
    newest = max((p.stat().st_mtime for p in data_dir.glob("*.h5")), default=0)
    return newest > out.stat().st_mtime


def request_changed(out: Path, t0) -> bool:
    """True if ``nusselt.json`` was computed for a different window request than ``t0``.

    Parameters
    ----------
    out : pathlib.Path
        ``nusselt.json``.
    t0 : float or "auto"
        The request now.

    Returns
    -------
    bool
        Also True for a file that records no request (written before requests were kept).
    """
    if not out.exists():
        return True
    rq = json.loads(out.read_text()).get("t0_request", "missing")
    if rq == "missing":
        return True
    if isinstance(rq, str) or isinstance(t0, str):
        return str(rq) != str(t0)
    return not np.isclose(float(rq), float(t0))


def newer(a: Path, b: Path) -> bool:
    """True if ``a`` exists and is newer than ``b`` (or ``b`` is missing).

    Parameters
    ----------
    a, b : pathlib.Path

    Returns
    -------
    bool
    """
    return a.exists() and (not b.exists() or a.stat().st_mtime > b.stat().st_mtime)


def _spectra_json_only(run: Path, t0: float) -> None:
    """Write ``outputs/spectra.json`` without the spectra figures."""
    from rbc.spectra import core as cs, cumulative as cu
    time, modes, data, attrs = cs.load_spectra(cs.spectra_files(run))
    time, data = cu.select_window(time, data, t0, 0.0)
    cu.write_json(run / "outputs" / "spectra.json", time, cu.summarize(time, modes, data, attrs), attrs)


def process(run: Path, recalc: bool = False, t0=None, plots: bool = True) -> list[str]:
    """Bring one run's ``outputs/`` up to date (steps 1-5 of the module docstring).

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    recalc : bool, optional
        Redo every step even if its output is newer than the data.
    t0 : float, "auto" or None, optional
        Averaging start; None means the run's AVG_TIME.
    plots : bool, optional
        Also write the figures.

    Returns
    -------
    list of str
        What was done (for the log); ``"report: <verdict>"`` last if the reports were written.
    """
    from rbc import cases as rc
    from rbc.analysis import nusselt, profiles, report

    run = Path(run)
    out = run / "outputs"
    out.mkdir(exist_ok=True)
    t0 = avg_time(run) if t0 is None else t0
    log, res, series, prof, resol = [], None, None, None, None
    if recalc or stale(out / "nusselt.json", run / "analysis") or request_changed(out / "nusselt.json", t0):
        res, series = nusselt.compute(run, t0)
        res["t0_request"] = t0
        (out / "nusselt.json").write_text(json.dumps(res, indent=1))
        log.append("nusselt")
    t_win = json.loads((out / "nusselt.json").read_text())["t0"]
    src = profiles.source(run)
    if src and (recalc or stale(out / "profiles.json", src[0]) or newer(out / "nusselt.json", out / "profiles.json")):
        try:
            prof = profiles.compute(run, t_win)
        except (FileNotFoundError, KeyError, ValueError) as e:
            (out / "profiles.json").unlink(missing_ok=True)
            log.append(f"profiles skipped ({type(e).__name__}: {e})")
        else:
            np.savez(out / "profiles.npz", **{k: v for k, v in prof.items() if k != "diag"})
            (out / "profiles.json").write_text(json.dumps(prof["diag"], indent=1))
            log.append("profiles")
    from rbc.spectra import core as cs
    spec = cs.spectra_files(run)
    spec_dir = spec[0].parent if spec else None
    if spec and (recalc or stale(out / "spectra.json", spec_dir) or newer(out / "nusselt.json", out / "spectra.json")):
        from rbc.spectra import cumulative
        if plots:
            cumulative.run(run, "auto", t_win, 0.0)
        else:
            _spectra_json_only(run, t_win)
        log.append("spectra")
    if spec and (recalc or stale(out / "resolution.json", spec_dir)
                 or newer(out / "nusselt.json", out / "resolution.json")
                 or newer(out / "profiles.json", out / "resolution.json")):
        from rbc.analysis import resolution
        s, spec, window = resolution.compute(run, t_win)
        (out / "resolution.json").write_text(json.dumps(s, indent=1, default=float))
        resol = (s, spec, window)
        log.append("resolution")
    if log or not (out / "integrity.txt").exists() or newer(out / "nusselt.json", out / "integrity.txt"):
        verd = report.write(run, res, series, prof, resol, plots)
        if rc.parse_run_path(run):
            from rbc.analysis import criteria
            try:
                criteria.write_run(run)
            except Exception as e:  # the criteria are a summary; never fail the analysis for them
                criteria.sync_integrity(out, f"-, criteria not written ({type(e).__name__}: {e})")
        log.append(f"report: {verd}")
    return log


def safe_process(run: Path, recalc: bool, t0, plots: bool) -> tuple[bool, str]:
    """:func:`process`, catching errors so that one run cannot stop a batch.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    recalc : bool
        Redo every step.
    t0 : float, "auto" or None
        Averaging start.
    plots : bool
        Also write the figures.

    Returns
    -------
    ok : bool
        False if a step raised.
    message : str
        One line for the log, or the traceback.
    """
    try:
        log = process(run, recalc, t0, plots)
    except Exception:
        return False, f"FAILED {run}\n{traceback.format_exc(limit=3)}"
    return True, f"{run}: {' '.join(log) or 'up to date'}"


def _t0_arg(v: str):
    """argparse type: a number or ``"auto"``."""
    return v if v == "auto" else float(v)


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.analysis.pipeline",
                                description="All analysis of one run, then its reports.")
    p.add_argument("run", type=Path, nargs="?", default=Path("."), help="run directory (default: .)")
    p.add_argument("--t0", type=_t0_arg, help="averaging start: a time or 'auto' (default: AVG_TIME)")
    p.add_argument("--recalculate", action="store_true", help="redo every step")
    p.add_argument("--no-plots", action="store_true", help="skip the figures")
    return p


def main(argv=None) -> None:
    """Run :func:`process` on one run directory.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    ok, msg = safe_process(a.run.resolve(), a.recalculate, a.t0, not a.no_plots)
    print(msg)
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
