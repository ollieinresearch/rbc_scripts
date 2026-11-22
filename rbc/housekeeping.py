"""Checkpoint housekeeping after a simulation job: check, archive, prune.

Run by the post-processing job (``post_job`` in ``shell/workflow.sh``) in the run
directory. Usage::

    python -m rbc.housekeeping RUN_DIR [--job JOBID] [--keep 2] [--archive auto|now|never]
                                       [--archive-days 7] [--dry-run]

Steps, in order:

1. **Did the simulation job end cleanly?** Its Slurm state must be COMPLETED with exit
   code 0:0 (from ``sacct``), and ``stop_reason.txt`` must be one of :data:`CLEAN`
   (reached the end time, the planned stop before the time limit, a manual
   ``scancel --signal=USR1``, or the memory guard). A job cancelled before it started
   changed nothing and is skipped.
2. **Does the newest checkpoint load?** Every task of the newest state set is read in
   full on this one process, with the same overlap reader the simulation uses
   (:mod:`rbc.vast`), and must be finite and of the run's resolution. The simulation's
   own loader needs the full solver, which does not fit in a one-node job at the
   largest resolutions; this reads the same bytes into plain arrays instead.
3. **Archive copy.** ``archive/state.h5`` is a single plain file holding that
   checkpoint, written while it is read in step 2. It is refreshed when it is missing or
   older than ``--archive-days`` (``--archive now`` forces it, e.g. when a run is
   declared converged). It is the only state copied to project space, and
   :func:`rbc.restart.choose` falls back to it when ``state/`` is empty.
4. **Prune.** All but the ``--keep`` newest readable state sets are deleted, in write
   (set-number) order, never the one ``restart/restart.h5`` points to.

If step 1 or 2 fails, nothing is archived or deleted: a line is added to ``PRUNE_HOLD``
in the run directory, and post jobs skip pruning while that file exists (delete it once
you have looked). Either way the job's row in ``jobs/jobs.csv`` gets ``pruned`` = yes
or no with the reason.
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np

from rbc import jobs, regrid
from rbc.io import set_files

#: Stop reasons (``stop_reason.txt``) after which the newest checkpoint is complete.
CLEAN = ("finished", "deadline", "SIGUSR1", "memory")
HOLD = "PRUNE_HOLD"
ARCHIVE = Path("archive") / "state.h5"


def sim_job_id(run: Path, given: str | None = None) -> tuple[str | None, str]:
    """The simulation job this post job follows.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    given : str, optional
        Job ID from the command line.

    Returns
    -------
    job_id : str or None
        The ID, or None if it cannot be found.
    source : str
        Where it came from (for the log).
    """
    if given:
        return str(given), "command line"
    m = re.fullmatch(r"post_(\d+)", os.environ.get("SLURM_JOB_NAME", ""))
    if m:
        return m.group(1), "post job name"
    rows = [r for r in jobs.read(run) if r.get("job_id")]
    if rows:
        return rows[-1]["job_id"], "last row of jobs.csv"
    return None, "not found"


def slurm_state(job_id: str, tries: int = 6, wait: float = 10.0) -> dict | None:
    """State, exit code and start time of a finished job, from ``sacct``.

    Retries while the accounting database still shows the job as running, which can
    happen for a few seconds after a dependent job starts.

    Parameters
    ----------
    job_id : str
        Slurm job ID.
    tries : int, optional
        Attempts.
    wait : float, optional
        Seconds between attempts.

    Returns
    -------
    dict or None
        ``state`` (e.g. ``COMPLETED``, ``CANCELLED``), ``exit`` (``"0:0"``) and
        ``started`` (False if the job never ran), or None if ``sacct`` gives nothing.
    """
    for i in range(tries):
        try:
            out = subprocess.run(["sacct", "-j", str(job_id), "-X", "-n", "-P", "-o", "State,ExitCode,Start"],
                                 capture_output=True, text=True, timeout=60).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            return None
        if not out:
            return None
        state, code, start = (out.splitlines()[0].split("|") + ["", "", ""])[:3]
        state = state.split()[0] if state else ""
        if state not in ("RUNNING", "COMPLETING", "PENDING") or i == tries - 1:
            return dict(state=state, exit=code, started=start not in ("", "Unknown", "None"))
        time.sleep(wait)
    return None


def stop_reason(run: Path) -> str | None:
    """Contents of ``stop_reason.txt``, or None if the job did not write one.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    str or None
    """
    p = run / "stop_reason.txt"
    return p.read_text().strip() if p.exists() else None


def _read_task(dset: h5py.Dataset, base: Path, index: int) -> np.ndarray:
    """One write of a task, whole, from a plain dataset or a virtual one's process files.

    Process files are opened one at a time (a full read of a large run touches thousands,
    more than the usual limit on open files), using the dataset's virtual mapping
    (:func:`rbc.vast._regions`) to place each block.
    """
    if not dset.is_virtual:
        return dset[index]
    from rbc.vast import _regions

    gshape, regions = _regions(dset, base)
    out = np.empty(gshape, dset.dtype)
    covered = 0
    for fname, dname, lo, hi in regions:
        with h5py.File(fname, "r") as f:
            d = f[dname]
            if tuple(d.shape[1:]) != tuple(h - l for l, h in zip(lo, hi)):
                raise ValueError(f"{fname}: {dname} has shape {d.shape[1:]}, the mapping says {lo}..{hi}")
            out[tuple(slice(l, h) for l, h in zip(lo, hi))] = d[index]
        covered += int(np.prod([h - l for l, h in zip(lo, hi)]))
    if covered != int(np.prod(gshape)):
        raise ValueError(f"{dset.name}: the process files cover {covered} of {int(np.prod(gshape))} values")
    return out


def check_state(path: Path, shape: tuple[int, int, int] | None = None,
                archive: Path | None = None) -> tuple[bool, str, float]:
    """Read the last write of a state set in full; optionally copy it to a plain file.

    Parameters
    ----------
    path : pathlib.Path
        ``state/state_s<N>.h5``.
    shape : tuple of int, optional
        Expected coefficient shape (Nx, Ny, Nz) of the largest task.
    archive : pathlib.Path, optional
        Write the checkpoint here as one plain write (via ``<archive>.part`` and a
        rename, so a failure leaves the previous archive in place).

    Returns
    -------
    ok : bool
        Whether every task was read, is finite and (if given) has the expected shape.
    message : str
        What failed, or a summary.
    sim_time : float
        Simulation time of the write (NaN if unreadable).
    """
    tmp = archive.with_suffix(".h5.part") if archive else None
    try:
        with h5py.File(path, "r") as f:
            t = f["scales/sim_time"][:]
            if t.size == 0:
                return False, f"{path.name} has no writes", float("nan")
            index = t.size - 1
            names = list(f["tasks"])
            biggest = max((f["tasks"][n].shape[-3:] for n in names), key=np.prod)
            if shape and regrid.is_coeff(path) and tuple(int(v) for v in biggest) != tuple(shape):
                return False, f"{path.name}: shape {tuple(biggest)}, params.conf gives {tuple(shape)}", float(t[index])
            g = h5py.File(tmp, "w") if tmp else None
            try:
                if g is not None:
                    g.attrs.update(dict(f.attrs))
                    g.attrs["writes"] = 1
                    g.attrs["archived_from"] = f"{path.resolve()} write {index}"
                    for k in regrid.SCALES:
                        if k in f["scales"]:
                            g.create_dataset(f"scales/{k}", data=f["scales"][k][[index]])
                    g.create_group("tasks")
                for n in names:
                    d = f["tasks"][n]
                    a = _read_task(d, path.parent, index)
                    if not np.all(np.isfinite(a)):
                        return False, f"{path.name}: task {n} has non-finite values", float(t[index])
                    if g is not None:
                        o = g.create_dataset(f"tasks/{n}", data=a[None])
                        for k, v in d.attrs.items():
                            o.attrs[k] = v
                    del a
            finally:
                if g is not None:
                    g.close()
    except Exception as e:
        if tmp:
            tmp.unlink(missing_ok=True)
        return False, f"{path.name}: {type(e).__name__}: {e}", float("nan")
    if tmp:
        os.replace(tmp, archive)
    return True, f"{path.name} (t = {t[index]:.6g}): {len(names)} tasks read, all finite", float(t[index])


def expected_shape(run: Path) -> tuple[int, int, int] | None:
    """Coefficient shape from the run's ``params.conf`` (RES_HOR, RES_HOR, RES_Z).

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    tuple of int or None
    """
    from rbc.resources import params

    p = params(run)
    if "RES_Z" in p and "RES_HOR" in p:
        return int(p["RES_HOR"]), int(p["RES_HOR"]), int(p["RES_Z"])
    return None


def hold(run: Path, job: str | None, reason: str, extra: str = "") -> None:
    """Add a line to ``PRUNE_HOLD`` (created if absent; earlier lines are kept).

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    job : str or None
        Simulation job ID.
    reason : str
        Why pruning was held.
    extra : str, optional
        Slurm state and stop reason, for the record.
    """
    line = f"{datetime.now().isoformat(timespec='seconds')} job {job or '?'}: {reason}" + (f" [{extra}]" if extra else "")
    with open(run / HOLD, "a") as f:
        f.write(line + "\n")
    print(f"HOLD: {line}\n      Pruning is off for this run until you delete {run / HOLD}.")


def archive_due(run: Path, mode: str, days: float) -> bool:
    """Whether to (re)write ``archive/state.h5`` this time.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    mode : {"auto", "now", "never"}
        ``auto``: if missing or older than ``days``.
    days : float
        Age limit for ``auto``.

    Returns
    -------
    bool
    """
    if mode == "never":
        return False
    p = run / ARCHIVE
    return mode == "now" or not p.exists() or time.time() - p.stat().st_mtime > days * 86400


def housekeep(run: Path, job: str | None = None, keep: int = 2, archive: str = "auto",
              days: float = 7.0, dry_run: bool = False) -> str:
    """Steps 1-4 of the module docstring for one run.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.
    job : str, optional
        Simulation job ID (default: from the post job's name, else the last row of
        ``jobs.csv``).
    keep : int, optional
        State sets kept on scratch.
    archive : {"auto", "now", "never"}, optional
        When to rewrite ``archive/state.h5``.
    days : float, optional
        Age after which ``auto`` rewrites it.
    dry_run : bool, optional
        Check only: no archive, no deletion, no ``PRUNE_HOLD``, no ``jobs.csv`` change.

    Returns
    -------
    str
        The value written to the job's ``pruned`` column.
    """
    run = Path(run).resolve()
    sets = set_files(run / "state", "state")
    job, src = sim_job_id(run, job)
    print(f"housekeeping {run}: simulation job {job} ({src}), {len(sets)} state sets")
    if not sets:
        print("  no state sets: nothing to check or prune")
        return "no: no state sets"

    def done(value: str) -> str:
        if job and not dry_run and not jobs.set_value(run, job, "pruned", value):
            print(f"  (no row for job {job} in jobs.csv to record pruned = {value!r})")
        return value

    reason = stop_reason(run)
    st = slurm_state(job) if job else None
    info = (f"slurm {st['state']} exit {st['exit']}" if st else "slurm state unknown") + f", stop_reason {reason}"
    print(f"  {info}")
    if st and st["state"] == "CANCELLED" and not st["started"]:
        print("  the job was cancelled before it started: nothing changed, nothing to do")
        return "no: job never started"
    problem = None
    if st is None:
        problem = "could not read the job's exit state from sacct"
    elif st["state"] != "COMPLETED" or st["exit"] != "0:0":
        problem = f"job ended {st['state']} with exit code {st['exit']}"
    elif reason not in CLEAN:
        problem = f"stop reason {reason!r} is not a clean stop" if reason else "no stop_reason.txt (crashed?)"
    if problem:
        if dry_run:
            print(f"  not a clean exit: {problem} (dry run: no {HOLD} written)")
        else:
            hold(run, job, problem, info)
        return done(f"no: {problem}")

    newest = sets[-1]
    write_archive = archive_due(run, archive, days) and not dry_run
    t_check = time.time()
    if write_archive:
        (run / ARCHIVE).parent.mkdir(exist_ok=True)
    ok, msg, _ = check_state(newest, expected_shape(run), run / ARCHIVE if write_archive else None)
    print(f"  load check: {msg} ({time.time() - t_check:.0f} s)")
    if not ok:
        if dry_run:
            print(f"  load check failed (dry run: no {HOLD} written)")
        else:
            hold(run, job, f"newest state failed the load check: {msg}", info)
        return done("no: newest state failed the load check")
    if write_archive:
        print(f"  wrote {run / ARCHIVE}")

    if (run / HOLD).exists():
        print(f"  {HOLD} exists: not pruning (delete it once you have looked)")
        return done(f"no: {HOLD} present")
    if dry_run:
        print(f"  dry run: would keep the {keep} newest readable sets and delete older ones")
        return "dry run"
    from rbc.restart import keep_and_prune

    before = {p.name for p in sets}
    kept = keep_and_prune(run, keep, prune=True)
    gone = sorted(before - {p.name for p in set_files(run / "state", "state")})
    value = f"yes: kept {', '.join(p.stem.split('_')[-1] for p in kept)}; deleted {len(gone)}"
    print(f"  {value}" + (f" ({', '.join(gone)})" if gone else ""))
    return done(value)


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.housekeeping",
                                description="Check, archive and prune a run's checkpoints after a job.")
    p.add_argument("run", type=Path, nargs="?", default=Path("."), help="run directory (default: .)")
    p.add_argument("--job", help="simulation job ID (default: from the post job's name post_<id>)")
    p.add_argument("--keep", type=int, default=2, help="state sets kept on scratch")
    p.add_argument("--archive", choices=("auto", "now", "never"), default="auto",
                   help="rewrite archive/state.h5: if older than --archive-days (auto), always, or never")
    p.add_argument("--archive-days", type=float, default=7.0, help="age limit for --archive auto")
    p.add_argument("--dry-run", action="store_true", help="check only; change nothing")
    return p


def main(argv=None) -> None:
    """Run :func:`housekeep` from the command line.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    if a.keep < 1:
        sys.exit("--keep must be at least 1")
    housekeep(a.run, a.job, a.keep, a.archive, a.archive_days, a.dry_run)


if __name__ == "__main__":
    main()
