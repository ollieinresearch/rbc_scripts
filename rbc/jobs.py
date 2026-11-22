"""The per-job log of a run, ``jobs/jobs.csv``.

The simulation appends one row per job (:func:`append`, on rank 0 at the end of the
job); the post-processing job fills in that row's ``pruned`` column
(:func:`set_value`). Nothing else can regenerate it, so it lives in ``jobs/`` next to
the job logs rather than in ``outputs/``, which only holds derived files.

Runs from before this version have ``outputs/jobs.csv`` with fewer columns. The first
write moves it to ``jobs/jobs.csv`` and widens its header; old rows keep blank cells in
the new columns. If both files exist (a job ran old code after the move), neither is
changed: :func:`read` returns the rows of both, and :func:`legacy_conflict` reports it.
"""
from __future__ import annotations

import csv
import os
from pathlib import Path

#: Columns of ``jobs/jobs.csv``, in order. The last six were added with the move to
#: ``jobs/``: timestepper, Dedalus version, rbc_scripts commit (``+dirty`` if the
#: checkout had uncommitted changes), the checkpoint the job started from and its write
#: number (``fresh`` for a random start), and what the post job did to old checkpoints.
FIELDS = ("finished", "job_id", "cluster", "nodes", "ranks", "cpus_per_rank", "mesh",
          "nx", "ny", "nz", "t_start", "t_end", "iter_start", "iter_end",
          "wall_s", "setup_s", "loop_s", "core_hours", "stop_reason",
          "stepper", "dedalus", "rbc_commit", "ic_file", "ic_write", "pruned")


def path(run: Path | str) -> Path:
    """Location of a run's job log.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.

    Returns
    -------
    pathlib.Path
        ``RUN/jobs/jobs.csv``.
    """
    return Path(run) / "jobs" / "jobs.csv"


def legacy_path(run: Path | str) -> Path:
    """Where runs from before this version kept the job log.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.

    Returns
    -------
    pathlib.Path
        ``RUN/outputs/jobs.csv``.
    """
    return Path(run) / "outputs" / "jobs.csv"


def legacy_conflict(run: Path | str) -> bool:
    """Whether a run has both the old and the new job log.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.

    Returns
    -------
    bool
    """
    return path(run).exists() and legacy_path(run).exists()


def _read_file(p: Path) -> tuple[list[str], list[dict]]:
    """Header and rows of one CSV file (empty if missing)."""
    if not p.exists():
        return [], []
    with open(p, newline="") as f:
        r = csv.DictReader(f)
        return list(r.fieldnames or []), list(r)


def _write_file(p: Path, rows: list[dict]) -> None:
    """Write ``rows`` with the full :data:`FIELDS` header, atomically (temporary file,
    then rename), keeping any extra columns at the end."""
    extra = [k for r in rows for k in r if k not in FIELDS]
    fields = list(FIELDS) + list(dict.fromkeys(extra))
    tmp = p.with_name(p.name + ".tmp")
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, p)


def migrate(run: Path | str) -> str | None:
    """Move ``outputs/jobs.csv`` to ``jobs/jobs.csv`` (widening its header).

    Does nothing if there is no old file. If both files exist, neither is touched.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.

    Returns
    -------
    str or None
        A message saying what happened, or None if there was nothing to do.
    """
    old, new = legacy_path(run), path(run)
    if not old.exists():
        return None
    if new.exists():
        return (f"WARNING: {old} and {new} both exist; left both unchanged. Merge them by hand "
                f"(rows are read from both meanwhile).")
    new.parent.mkdir(parents=True, exist_ok=True)
    _, rows = _read_file(old)
    _write_file(new, rows)
    old.unlink()
    return f"moved {old} to {new}"


def read(run: Path | str) -> list[dict]:
    """Every job row of a run.

    Rows from ``outputs/jobs.csv`` whose job ID is not in ``jobs/jobs.csv`` are
    included too, so nothing is lost while both files exist.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.

    Returns
    -------
    list of dict
        One dict per job, in file order (new file first); missing columns are absent.
    """
    _, rows = _read_file(path(run))
    _, old = _read_file(legacy_path(run))
    seen = {r.get("job_id") for r in rows}
    return rows + [r for r in old if r.get("job_id") not in seen or not r.get("job_id")]


def append(run: Path | str, row: dict) -> None:
    """Append one job's row, migrating the old file and widening an old header first.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.
    row : dict
        Values for :data:`FIELDS`; missing keys are left blank.
    """
    msg = migrate(run)
    if msg:
        print(msg)
    p = path(run)
    p.parent.mkdir(parents=True, exist_ok=True)
    header, rows = _read_file(p)
    if p.exists() and tuple(header[:len(FIELDS)]) != FIELDS:
        _write_file(p, rows)                   # old header: rewrite with the full one
        header, _ = _read_file(p)
    new = not p.exists()
    with open(p, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header if header else list(FIELDS), restval="",
                           extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in FIELDS})


def set_value(run: Path | str, job_id: str, column: str, value: str) -> bool:
    """Set one cell of the row of job ``job_id`` (the last such row).

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.
    job_id : str
        Slurm job ID of the simulation job.
    column : str
        Column of :data:`FIELDS`.
    value : str
        New value.

    Returns
    -------
    bool
        False if the run has no row for that job (nothing written).
    """
    msg = migrate(run)
    if msg:
        print(msg)
    p = path(run)
    _, rows = _read_file(p)
    hits = [r for r in rows if r.get("job_id") == str(job_id)]
    if not hits:
        return False
    hits[-1][column] = value
    _write_file(p, rows)
    return True
