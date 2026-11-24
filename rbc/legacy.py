"""Runs made with the Dedalus v2 scripts (before 2025); their labels end in ``_v2``.

Those scripts (``rayleigh_benard_script3D.py`` with a fixed timestep, and
``rayleigh_benard_script3D-2.py`` with a CFL timestep) wrote a single file handler,
``analysis``, every 100 iterations. Its tasks differ from today's:

* ``avg_wT`` and ``avg_K`` are **running time integrals** of volume averages,
  ``I(t) = ∫ <w T_tot> dt'`` and ``∫ <|u|^2> dt'``. They were problem variables advanced
  with ``dt(avg_wT) = <w (T + 1/2 - z)>``, so they are in the checkpoints and continue
  through restarts.
* ``avg_T``, ``avg_T_sq``, ``avg_u_sq``, ``avg_v_sq`` (fixed-timestep script only) and
  ``avg_w_sq`` are running time integrals of horizontal averages: profiles on the z grid
  at scale 1, with z in [-1/2, 1/2]. ``T`` there is the deviation from the conduction
  profile, ``T_tot = T + 1/2 - z``.
* ``h_avg_K`` is ``avg_u_sq + avg_v_sq + avg_w_sq`` (``avg_u_sq + avg_w_sq`` in the CFL
  script); it marks the format (:data:`MARKER`).
* The rest are point values at the origin (``T``, ``u``, ..., ``T_zz``) and ``Ra``, ``Pr``.

The units are free-fall units, as now. There is no ``⟨|∇T|²⟩`` or ``⟨|ω|²⟩``, no
``horizontal_analysis`` and no spectra.

The mean over [t_a, t_b] of an integrated quantity is exact:
``(I(t_b) - I(t_a)) / (t_b - t_a)``. The means over the successive output intervals give
the time series that the statistics use (:func:`to_rates`), which is also what the old
``analysis.py`` called the instantaneous Nu.
"""
from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np

from rbc import io

#: Task found only in the v2 analysis files.
MARKER = "h_avg_K"
#: Analysis tasks that are running time integrals of volume averages.
VOLUME_INTEGRALS = ("avg_wT", "avg_K")
#: Analysis tasks that are running time integrals of horizontal-average profiles.
PROFILE_INTEGRALS = ("avg_T", "avg_T_sq", "avg_u_sq", "avg_v_sq", "avg_w_sq", "h_avg_K")


def is_v2(folder: Path | str) -> bool:
    """Whether a file-handler folder holds v2 analysis output.

    Parameters
    ----------
    folder : str or pathlib.Path
        Usually ``RUN/analysis``.

    Returns
    -------
    bool
        True if its first set has the :data:`MARKER` task.
    """
    files = io.set_files(folder)
    if not files:
        return False
    with h5py.File(files[0], "r") as h:
        return MARKER in h.get("tasks", {})


def to_rates(t: np.ndarray, data: dict, keys=VOLUME_INTEGRALS) -> tuple[np.ndarray, dict, np.ndarray]:
    """Turn running time integrals into means over each output interval.

    Parameters
    ----------
    t : numpy.ndarray
        Sample times, increasing (as :func:`rbc.io.load_series` returns them).
    data : dict
        Task -> array with time first.
    keys : iterable of str, optional
        Tasks that are integrals; other tasks keep their value at the start of each
        interval.

    Returns
    -------
    tm : numpy.ndarray
        Midpoint of each interval.
    out : dict
        Same keys; integrals replaced by ``(I[i+1] - I[i]) / (t[i+1] - t[i])``.
    dt : numpy.ndarray
        Interval lengths, so that ``sum(x * dt) / sum(dt)`` is the exact mean.

    Raises
    ------
    ValueError
        If an integral of a positive quantity (``avg_K``) decreases, which means the
        task is not an integral after all.
    """
    keep = np.concatenate([[True], np.diff(t) > 0])
    t = t[keep]
    dt = np.diff(t)
    out = {}
    for k, v in data.items():
        v = v[keep]
        if k in keys:
            out[k] = np.diff(v, axis=0) / dt.reshape((-1,) + (1,) * (v.ndim - 1))
        else:
            out[k] = v[:-1]
    if "avg_K" in keys and "avg_K" in out and np.any(out["avg_K"] < 0):
        raise ValueError("avg_K decreases: these analysis files do not hold time integrals")
    return 0.5 * (t[1:] + t[:-1]), out, dt


def interval_mean(x: np.ndarray, dt: np.ndarray) -> float:
    """Exact mean over consecutive output intervals.

    Parameters
    ----------
    x : numpy.ndarray
        Interval means (:func:`to_rates`).
    dt : numpy.ndarray
        Interval lengths.

    Returns
    -------
    float
    """
    return float(np.sum(x * dt) / np.sum(dt))


def z_grid(folder: Path | str, n: int) -> np.ndarray | None:
    """The z grid of a v2 profile, from ``scales/z/<scale>`` in the first set.

    Parameters
    ----------
    folder : str or pathlib.Path
        File-handler folder.
    n : int
        Number of points of the profile.

    Returns
    -------
    numpy.ndarray or None
        The grid (z in [-1/2, 1/2]), or None if no z scale of that length exists.
    """
    files = io.set_files(folder)
    with h5py.File(files[0], "r") as h:
        zs = h.get("scales/z")
        if zs is None:
            return None
        for k in zs:
            if isinstance(zs[k], h5py.Dataset) and zs[k].size == n:
                return np.asarray(zs[k][:], float)
    return None
