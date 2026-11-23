"""Copy the run tree's keep list to the archive (Trillium scratch -> project), never
overwriting data.

    python -m rbc.archive SRC DEST [--apply] [--verbose] [--recent-minutes 60]

Without ``--apply`` it only reports what it would do (a dry run). Use only the standard
library, so it runs on a data-mover node without the simulation environment
(``shell/archive.sh`` sets the path). Every run folder ``SRC/ra*/pr*/<label>`` with a
conforming label (:func:`conforming`) is archived to the same relative path under DEST.

Kept per run (:data:`KEEP_DIRS`, :data:`KEEP_FILES`): ``analysis/``,
``horizontal_analysis/``, ``spectra/``, ``outputs/``, ``jobs/``, ``archive/state.h5`` (the
one checkpoint, from :mod:`rbc.housekeeping`), ``params.conf``, ``run_sim*.sh``,
``stop_reason.txt`` and ``origin.txt``. Never copied: ``state/``, ``restart/``,
``snapshots/``, ``watchdog/``, ``visualization/`` and anything else. ``SRC/results.csv`` is
copied too.

Each file is classed by what may change it (:func:`kind`) and handled as follows:

``write-once``
    Output sets (a job's sets never change once the job ends: Dedalus starts a new set
    number on every restart), job logs and ``origin.txt``. Copied if missing; if the
    archive's copy differs, it is a **conflict**: reported, never overwritten.
``job table``
    ``jobs/jobs.csv``. Updated if newer and every job in the archived copy is still in
    it; otherwise a conflict.
``derived``
    ``outputs/``, ``archive/state.h5``, ``params.conf``, ``run_sim*.sh``,
    ``stop_reason.txt``, ``results.csv``: updated when the working copy is newer; a
    conflict if the archive's copy is newer.

Files only in the archive are listed, never deleted. A run with a running job
(``squeue``) or with a file changed in the last ``--recent-minutes`` is skipped, so no
file is copied while it is being written. Folders that are not conforming runs are
listed with the reason and not copied. Copies go to a temporary name in the
destination folder and are renamed when complete, with modification times preserved.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

KEEP_DIRS = ("analysis", "horizontal_analysis", "spectra", "outputs", "jobs")
KEEP_FILES = ("archive/state.h5", "params.conf", "stop_reason.txt", "origin.txt")
KEEP_GLOBS = ("run_sim*.sh",)
#: Label suffixes that mark a variant run (as in rbc.cases.parse_label).
VARIANT_RE = re.compile(r"^(rk\d+|rksmr|sbdf\d|cnab\d|mcnab\d|cnlf\d|safety\d+(p\d+)?)$", re.I)
LABEL_RE = re.compile(r"^(?P<nums>\d+(?:_\d+)?)(?:_Gam[\d.]+_[\d.]+(?P<suffix>(?:_[A-Za-z0-9]+)*))?$")
PARAM_RE = re.compile(r"^(ra|pr)\d+(\.\d+)?e[-+]?\d+$")


def conforming(label: str) -> str | None:
    """Why a run label does not follow the naming convention, or None if it does.

    Conforming: ``<N_z>[_<N_x>]_Gam<Lx>_<Ly>`` with optional timestepper or safety
    suffixes (``_rk443``, ``_safety2``), or the older ``<N_z>_<N_x>``.

    Parameters
    ----------
    label : str
        Last part of the run path.

    Returns
    -------
    str or None
    """
    m = LABEL_RE.match(label)
    if not m:
        return "label is not <N_z>[_<N_x>]_Gam<Lx>_<Ly>[_suffix]"
    if "_Gam" not in label and "_" not in m["nums"]:
        return "label has no _Gam part and no N_x"
    bad = [t for t in (m["suffix"] or "").split("_") if t and not VARIANT_RE.match(t)]
    if bad:
        return f"unknown label suffix {'_'.join(bad)!r}"
    return None


def kind(rel: str) -> str:
    """Class of a file by its path inside a run (see the module docstring).

    Parameters
    ----------
    rel : str
        Path relative to the run folder, with ``/`` separators.

    Returns
    -------
    str
        ``"write-once"``, ``"job table"`` or ``"derived"``.
    """
    top = rel.split("/", 1)[0]
    if top in ("analysis", "horizontal_analysis", "spectra") or rel == "origin.txt":
        return "write-once"
    if rel == "jobs/jobs.csv":
        return "job table"
    if top == "jobs":
        return "write-once"
    return "derived"


def keep_list(run: Path) -> list[str]:
    """Files of a run to archive, relative to the run folder.

    Parameters
    ----------
    run : pathlib.Path
        Run folder.

    Returns
    -------
    list of str
        Sorted relative paths (symbolic links are left out).
    """
    out = []
    for d in KEEP_DIRS:
        for root, _, files in os.walk(run / d):
            for f in files:
                p = Path(root, f)
                if not p.is_symlink() and not f.endswith((".rbc-part", ".tmp")):
                    out.append(p.relative_to(run).as_posix())
    for f in KEEP_FILES:
        if (run / f).is_file() and not (run / f).is_symlink():
            out.append(f)
    for g in KEEP_GLOBS:
        out += [p.name for p in run.glob(g) if p.is_file() and not p.is_symlink()]
    return sorted(set(out))


def running_dirs() -> set[str] | None:
    """Working directories of this user's running jobs, or None if ``squeue`` fails.

    Returns
    -------
    set of str or None
    """
    try:
        r = subprocess.run(["squeue", "--me", "-h", "-t", "RUNNING,COMPLETING", "-o", "%Z"],
                           capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    if r.returncode:
        return None
    return {os.path.realpath(line.strip()) for line in r.stdout.splitlines() if line.strip()}


def _same(a: os.stat_result, b: os.stat_result) -> bool:
    """Same size and modification time (to the second)."""
    return a.st_size == b.st_size and int(a.st_mtime) == int(b.st_mtime)


def _job_ids(p: Path) -> set[str] | None:
    """Job IDs in a jobs.csv, or None if it cannot be read."""
    try:
        with open(p, newline="") as f:
            return {r.get("job_id", "") for r in csv.DictReader(f)}
    except (OSError, csv.Error):
        return None


def decide(src: Path, dst: Path, k: str) -> tuple[str, str]:
    """What to do with one file.

    Parameters
    ----------
    src, dst : pathlib.Path
        Working copy and archive copy.
    k : str
        Its class (:func:`kind`).

    Returns
    -------
    action : str
        ``"new"``, ``"update"``, ``"same"`` or ``"conflict"``.
    why : str
        For conflicts and updates, a short explanation.
    """
    if not dst.exists():
        return "new", ""
    s, d = src.stat(), dst.stat()
    if _same(s, d):
        return "same", ""
    if k == "write-once":
        return "conflict", (f"write-once file differs (scratch {s.st_size} B, "
                            f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(s.st_mtime))}; archive "
                            f"{d.st_size} B, {time.strftime('%Y-%m-%d %H:%M', time.localtime(d.st_mtime))})")
    if d.st_mtime > s.st_mtime:
        return "conflict", "the archive's copy is newer than scratch's"
    if k == "job table":
        a, b = _job_ids(src), _job_ids(dst)
        if a is None or b is None:
            return "conflict", "cannot read one of the jobs.csv files"
        lost = sorted(b - a)
        if lost:
            return "conflict", f"jobs in the archive's jobs.csv missing from scratch's: {', '.join(lost[:5])}"
    return "update", "newer on scratch"


def copy(src: Path, dst: Path) -> None:
    """Copy with metadata to a temporary name next to ``dst``, then rename onto it.

    Parameters
    ----------
    src, dst : pathlib.Path
        Source file and destination path.
    """
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.rbc-part")
    shutil.copy2(src, tmp)
    os.replace(tmp, dst)


def scan(src_root: Path) -> tuple[list[Path], list[tuple[str, str]]]:
    """Conforming run folders, and everything else in the tree with the reason it is
    not archived.

    Parameters
    ----------
    src_root : pathlib.Path
        Top of the run tree.

    Returns
    -------
    runs : list of pathlib.Path
    skipped : list of tuple of str
        ``(relative path, reason)``.
    """
    runs, skipped = [], []
    for ra in sorted(src_root.iterdir()):
        rel = ra.relative_to(src_root).as_posix()
        if ra.name in ("results.csv", "results.parquet") or ra.name.startswith("analyse_"):
            continue
        if not ra.is_dir() or not ra.name.startswith("ra") or not PARAM_RE.match(ra.name):
            skipped.append((rel, "not an ra* folder"))
            continue
        for pr in sorted(ra.iterdir()):
            rel = pr.relative_to(src_root).as_posix()
            if not pr.is_dir() or not PARAM_RE.match(pr.name) or not pr.name.startswith("pr"):
                skipped.append((rel, "not a pr* folder"))
                continue
            for run in sorted(pr.iterdir()):
                rel = run.relative_to(src_root).as_posix()
                if run.name == "outputs" and run.is_dir():
                    continue                     # comparisons of the runs (rebuilt by analyse.sh)
                if not run.is_dir():
                    skipped.append((rel, "file at the Pr level, not in a run folder"))
                    continue
                if run.is_symlink():
                    skipped.append((rel, "symbolic link"))
                    continue
                why = conforming(run.name)
                if why:
                    skipped.append((rel, why))
                else:
                    runs.append(run)
    return runs, skipped


def archive(src_root: Path, dst_root: Path, apply: bool = False, verbose: bool = False,
            recent_min: float = 60.0) -> int:
    """Archive the tree (see the module docstring) and print what was done.

    Parameters
    ----------
    src_root, dst_root : pathlib.Path
        Working tree and archive.
    apply : bool, optional
        Copy; otherwise only report.
    verbose : bool, optional
        List every file copied, not only counts.
    recent_min : float, optional
        Skip runs with a file in the keep list changed this recently (minutes).

    Returns
    -------
    int
        Number of conflicts (the exit status is 1 if any).
    """
    src_root, dst_root = src_root.resolve(), dst_root.resolve()
    if dst_root == src_root or src_root in dst_root.parents:
        sys.exit("DEST must not be inside SRC")
    runs, skipped = scan(src_root)
    active = running_dirs()
    print(f"{'ARCHIVE' if apply else 'DRY RUN (nothing copied; add --apply)'}: {src_root} -> {dst_root}")
    print(f"{len(runs)} run folders" + ("" if active is not None else
          "; squeue unavailable, so running jobs are detected only by recent changes"))
    totals = dict(new=0, update=0, same=0, conflict=0, bytes=0)
    conflicts, held, only_dst, old_states = [], [], [], []
    now = time.time()
    for run in runs:
        rel_run = run.relative_to(src_root).as_posix()
        if active is not None and os.path.realpath(run) in active:
            held.append((rel_run, "a job is running in it"))
            continue
        files = keep_list(run)
        newest = max(((run / f).stat().st_mtime for f in files), default=0)
        if now - newest < recent_min * 60:
            held.append((rel_run, f"a file changed {int((now - newest) / 60)} min ago (job running?)"))
            continue
        counts = dict(new=0, update=0, same=0, conflict=0)
        for f in files:
            s, d = run / f, dst_root / rel_run / f
            act, why = decide(s, d, kind(f))
            counts[act] += 1
            if act == "conflict":
                conflicts.append((f"{rel_run}/{f}", why))
                continue
            if act in ("new", "update"):
                totals["bytes"] += s.stat().st_size
                if verbose or act == "update":
                    print(f"  {act:7s} {rel_run}/{f}" + (f" ({why})" if why else ""))
                if apply:
                    copy(s, d)
        dst_run = dst_root / rel_run
        if dst_run.is_dir():
            have = set(files)
            extra = [p for p in keep_list(dst_run) if p not in have]
            if extra:
                only_dst.append((rel_run, len(extra), extra[:3]))
            if (dst_run / "state").is_dir():
                old_states.append(rel_run)
        for k in counts:
            totals[k] += counts[k]
        if counts["new"] or counts["update"] or counts["conflict"]:
            print(f"{rel_run}: {counts['new']} new, {counts['update']} updated, {counts['same']} unchanged, "
                  f"{counts['conflict']} conflicts")
    for name in ("results.csv", "results.parquet"):
        s, d = src_root / name, dst_root / name
        if s.is_file():
            act, why = decide(s, d, "derived")
            if act == "conflict":
                conflicts.append((name, why))
            elif act != "same":
                print(f"  {act:7s} {name}")
                if apply:
                    copy(s, d)
    dst_runs = {p.relative_to(dst_root).as_posix() for p in dst_root.glob("ra*/pr*/*") if p.is_dir()} \
        if dst_root.is_dir() else set()
    gone = sorted(dst_runs - {r.relative_to(src_root).as_posix() for r in runs} - {s for s, _ in skipped}
                  - {r for r in dst_runs if r.endswith("/outputs")})

    print(f"\n{'Copied' if apply else 'Would copy'}: {totals['new']} new and {totals['update']} updated files "
          f"({totals['bytes'] / 2**30:.2f} GiB); {totals['same']} already archived.")
    if conflicts:
        print(f"\nCONFLICTS ({len(conflicts)}): not copied; decide by hand")
        for p, why in conflicts:
            print(f"  {p}: {why}")
    if held:
        print(f"\nRUNS SKIPPED THIS TIME ({len(held)}): archive them once idle")
        for p, why in held:
            print(f"  {p}: {why}")
    if skipped:
        print(f"\nNOT ARCHIVED ({len(skipped)}): not conforming run folders")
        for p, why in skipped:
            print(f"  {p}: {why}")
    if only_dst:
        print(f"\nFILES ONLY IN THE ARCHIVE ({len(only_dst)} runs): kept there, not deleted")
        for p, n, ex in only_dst:
            print(f"  {p}: {n} files, e.g. {', '.join(ex)}")
    if old_states:
        print(f"\nOLD-STYLE state/ FOLDERS IN THE ARCHIVE ({len(old_states)} runs): from the earlier backup; "
              f"archive/state.h5 replaces them, so they can go once it is archived")
        for p in old_states:
            print(f"  {p}/state")
    if gone:
        print(f"\nRUNS ONLY IN THE ARCHIVE ({len(gone)}): not on scratch")
        for p in gone:
            print(f"  {p}")
    return len(conflicts)


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.archive",
                                description="Copy the run tree's keep list to the archive without overwriting data.")
    p.add_argument("src", type=Path, help="working tree, e.g. $SCRATCH/ollie_rb_data/3d")
    p.add_argument("dest", type=Path, help="archive, e.g. ~/links/projects/rrg-goluskin/ollie/ollie_rb_data/3d")
    p.add_argument("--apply", action="store_true", help="copy (default: report only)")
    p.add_argument("--verbose", "-v", action="store_true", help="list every file copied")
    p.add_argument("--recent-minutes", type=float, default=60.0,
                   help="skip runs with a file changed this recently (default 60)")
    return p


def main(argv=None) -> None:
    """Run :func:`archive` from the command line; exit status 1 if there were conflicts.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    if not a.src.is_dir():
        sys.exit(f"{a.src} is not a directory")
    n = archive(a.src, a.dest, a.apply, a.verbose, a.recent_minutes)
    sys.exit(1 if n else 0)


if __name__ == "__main__":
    main()
