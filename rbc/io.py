"""Reading Dedalus file-handler output across restarts.

Every job writes new sets (``analysis_s1.h5``, ``analysis_s2.h5``, ...). A restart
resumes from the last *state* write, which is earlier than the last analysis write, so
consecutive sets overlap in time. The later set is the trajectory that continues, so it
wins: earlier sets are truncated at the first time of each later set. Only the
surviving rows are read from disk.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import h5py
import numpy as np

_SET_RE = re.compile(r"_s(\d+)\.h5$")


def set_files(folder: Path | str, name: str | None = None) -> list[Path]:
    """The set files of one file handler, in set order.

    Parameters
    ----------
    folder : str or pathlib.Path
        File-handler folder, e.g. ``RUN/analysis``.
    name : str, optional
        Handler name (default: the folder's name).

    Returns
    -------
    list of pathlib.Path
        ``<name>_s<N>.h5`` files sorted by N (not alphabetically: s10 after s9). Failing
        those, ``<prefix>_<name>_s<N>.h5`` (the Dedalus v2 scripts named sets after the run,
        e.g. ``96x96x48_Gam2_2_ra1e05_pr3e-01_analysis_s1.h5``); failing those, a single
        ``<name>.h5`` made by ``merge_sets``. A ``<name>.h5`` next to set files is a merged
        copy of them and is ignored.
    """
    folder = Path(folder)
    name = name or folder.name
    key = lambda p: int(_SET_RE.search(p.name).group(1))
    for pattern in (f"{name}_s*.h5", f"*_{name}_s*.h5"):
        files = [p for p in folder.glob(pattern) if _SET_RE.search(p.name)]
        if files:
            return sorted(files, key=key)
    merged = folder / f"{name}.h5"
    return [merged] if merged.is_file() else []


def set_number(path: Path | str) -> int:
    """Set number of a file from :func:`set_files` (0 for a merged ``<name>.h5``).

    Parameters
    ----------
    path : str or pathlib.Path

    Returns
    -------
    int
    """
    m = _SET_RE.search(Path(path).name)
    return int(m.group(1)) if m else 0


def times(path: Path) -> np.ndarray | None:
    """Write times of a set file.

    Parameters
    ----------
    path : pathlib.Path

    Returns
    -------
    numpy.ndarray or None
        ``scales/sim_time``, or None if the file has none (a set without writes).
    """
    with h5py.File(path, "r") as h:
        t = h.get("scales/sim_time")
        return None if t is None else t[:]


def has_writes(folder: Path | str, name: str | None = None) -> bool:
    """Whether any set of a file handler holds at least one write.

    Parameters
    ----------
    folder : str or pathlib.Path
        File-handler folder.
    name : str, optional
        Handler name (default: the folder's name).

    Returns
    -------
    bool
    """
    for f in set_files(folder, name):
        try:
            t = times(f)
        except OSError:
            continue
        if t is not None and t.size:
            return True
    return False


def plan_reads(files, t_min=-np.inf, t_max=np.inf):
    """Which rows of which files make one monotonic time series.

    Parameters
    ----------
    files : list of pathlib.Path
        Set files in set order (:func:`set_files`).
    t_min, t_max : float, optional
        Time window.

    Returns
    -------
    list of tuple
        ``(file, i0, i1)``: rows ``i0:i1`` of each file, later sets winning where they
        overlap. A set without writes (no ``scales/sim_time``, or an empty one: a job
        killed before its first write, or an empty merged file) is left out with a warning.
    """
    segs = []
    for f in files:
        t = times(f)
        if t is None or t.size == 0:
            print(f"WARNING {f}: no writes (no scales/sim_time), skipped", file=sys.stderr)
            continue
        kept = []
        for g, i0, i1, tg in segs:
            i1 = min(i1, int(np.searchsorted(tg, t[0], "left")))
            if i1 > i0:
                kept.append((g, i0, i1, tg))
        segs = kept + [(f, 0, t.size, t)]
    out = []
    for f, i0, i1, t in segs:
        a = max(i0, int(np.searchsorted(t, t_min, "left")))
        b = min(i1, int(np.searchsorted(t, t_max, "right")))
        if b > a:
            out.append((f, a, b))
    return out


def _squeeze(a: np.ndarray) -> np.ndarray:
    """Drop singleton axes after the first (time) axis."""
    keep = [0] + [i for i in range(1, a.ndim) if a.shape[i] != 1]
    return a.reshape([a.shape[i] for i in keep])


def load_series(folder, tasks, t_min=-np.inf, t_max=np.inf, name=None, optional=()):
    """Time series of file-handler tasks across all sets.

    Parameters
    ----------
    folder : str or pathlib.Path
        File-handler folder.
    tasks : list of str
        Task names to read.
    t_min, t_max : float, optional
        Time window.
    name : str, optional
        Handler name (default: the folder's name).
    optional : iterable of str, optional
        Tasks that may be missing from the files (skipped instead of an error).

    Returns
    -------
    t : numpy.ndarray
        Sample times.
    data : dict
        Task -> array of shape ``(nt, ...)`` with singleton spatial axes removed.

    Raises
    ------
    FileNotFoundError
        If no data falls in the window.
    KeyError
        If a required task is missing.
    """
    plan = plan_reads(set_files(folder, name), t_min, t_max)
    if not plan:
        raise FileNotFoundError(f"no data in {folder} for t in [{t_min}, {t_max}]")
    with h5py.File(plan[0][0], "r") as h:
        present = set(h["tasks"])
    missing = [k for k in tasks if k not in present and k not in optional]
    if missing:
        raise KeyError(f"{folder}: missing tasks {missing}")
    tasks = [k for k in tasks if k in present]

    ts, chunks = [], {k: [] for k in tasks}
    for f, a, b in plan:
        with h5py.File(f, "r") as h:
            gone = [k for k in tasks if k not in h["tasks"]]
            if gone:
                raise KeyError(f"{f}: missing tasks {gone}, which {plan[0][0].name} has")
            ts.append(h["scales/sim_time"][a:b])
            for k in tasks:
                chunks[k].append(h["tasks"][k][a:b])
    return np.concatenate(ts), {k: _squeeze(np.concatenate(v)) for k, v in chunks.items()}


def task_grid(folder, task, axis=-1, name=None, file=None) -> np.ndarray | None:
    """Grid that Dedalus attached to a task as an HDF5 dimension scale.

    Parameters
    ----------
    folder : str or pathlib.Path
        File-handler folder.
    task : str
        Task name.
    axis : int, optional
        Axis of the task dataset (default: the last, z for a profile).
    name : str, optional
        Handler name.
    file : pathlib.Path, optional
        The set to read it from (default: the folder's first set). Give the set the data
        came from: an earlier set may be at another resolution.

    Returns
    -------
    numpy.ndarray or None
        The grid, or None if no scale is attached.
    """
    with h5py.File(file or set_files(folder, name)[0], "r") as h:
        d = h["tasks"][task]
        dims = d.dims[axis % d.ndim]
        return dims[0][:] if len(dims) else None


def time_mean(t: np.ndarray, x: np.ndarray, axis: int = 0) -> np.ndarray:
    """Simpson-rule time average.

    Parameters
    ----------
    t : numpy.ndarray
        Sample times.
    x : numpy.ndarray
        Samples, time along ``axis``.
    axis : int, optional
        Time axis of ``x``.

    Returns
    -------
    numpy.ndarray
        Average over time.
    """
    from scipy.integrate import simpson
    return simpson(x, x=t, axis=axis) / (t[-1] - t[0])
