"""Time-averaged horizontal-mean profiles and boundary layers of one run.

Writes ``outputs/profiles.npz`` (profiles, for figures), ``outputs/profiles.json``
(scalar diagnostics, for :mod:`rbc.collect`) and ``outputs/profiles.pdf``. Usage::

    python -m rbc.analysis.profiles RUN_DIR [--t0 T] [--t1 T] [--no-plot]

Free-fall units, as in the simulation. Boundary-layer thicknesses (mean of bottom and
top): ``delta_T`` = 1/(2 Nu) from the wall gradient; ``delta_T_rms`` and ``delta_u``,
the distance from the wall to the peak of theta_rms and of the horizontal rms velocity;
``delta_u_slope``, where the wall tangent of the rms velocity reaches its peak value.
``n_*`` is the number of Chebyshev nodes of the simulation grid inside each layer (empty
when the thickness is not defined). The file's z grid is centred on its own midpoint,
since files store it on [0, 1] or (early v3 runs) on [-1/2, 1/2]; ``z_span`` is compared
with the span of Gauss points on the unit height, and a mismatch is a CHECK in the
integrity report (:func:`z_span_ok`).
``uh_peak`` is that peak value and ``u_wall_slope`` the wall gradient of the horizontal rms
velocity (the rms wall shear rate), so ``delta_u_slope = uh_peak / u_wall_slope``.

Runs made with the Dedalus v2 scripts have no ``horizontal_analysis/``; their profiles are
running time integrals in ``analysis/`` (:mod:`rbc.legacy`), read from there instead. The
CFL version of those scripts wrote no ``avg_v_sq``, so for its runs the horizontal-velocity
quantities (``uh_rms``, ``delta_u``, ``delta_u_slope``, ``uh_peak``, ``u_wall_slope``,
``Re_rms``) are left out.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import Chebyshev

from rbc import io, legacy
from rbc.cases import parse_run_path

TASKS = ["avg_T", "avg_u_sq", "avg_v_sq", "avg_w_sq"]
OPTIONAL = ["avg_T_sq", "havg_wT"]


#: Tolerance on wall values when recognising how a file stores temperature.
WALL_TOL = 0.05


def total_temperature(z: np.ndarray, T: np.ndarray, Tsq: np.ndarray | None) -> tuple:
    """Mean and mean-square of the total temperature (1 at the bottom, 0 at the top),
    whatever the file stored.

    Files store either the total temperature, possibly offset (current runs: on [0, 1];
    a centred convention: on [-1/2, 1/2]), or the perturbation about the conduction
    profile b0 = 1/2 - z (zero at both walls). The form is recognised from the wall
    values of the Chebyshev interpolant: wall values one unit apart are a total, both zero
    a perturbation. The mean square may follow its own convention, so it is recognised
    separately: if the file's variable is X = T - s(z), its wall values are those of
    (T - s)², and <T²> = <X²> + 2 s <X> + s² with <X> = <T> - s.

    Parameters
    ----------
    z : numpy.ndarray
        Centred, sorted grid (Gauss points on [-1/2, 1/2]).
    T : numpy.ndarray
        Mean temperature as stored.
    Tsq : numpy.ndarray or None
        Mean square as stored.

    Returns
    -------
    T : numpy.ndarray
        Total mean temperature.
    Tsq : numpy.ndarray or None
        Total mean square (None if not given or not recognised).
    forms : dict
        ``T_form`` and ``T_sq_form``: ``total`` (with the offset removed, if any),
        ``perturbation``, or ``unknown (walls a, b)``; a total that is hot at the top is
        ``unknown``, since the solver heats from below.
    """
    walls = lambda f: Chebyshev.fit(z, f, deg=z.size - 1, domain=[-0.5, 0.5])(np.array([-0.5, 0.5]))
    b0 = 0.5 - z
    tb, tt = walls(T)
    if abs(tb - tt - 1) < WALL_TOL:
        off = 0.5 * (tb + tt) - 0.5
        s, form = (0.0, "total") if abs(off) < WALL_TOL else (off, f"total, offset {off:+.3g} removed")
    elif abs(tb) < WALL_TOL and abs(tt) < WALL_TOL:
        s, form = -b0, "perturbation"
    else:
        s, form = 0.0, f"unknown (walls {tb:.3g}, {tt:.3g})"
    T_tot = T - s
    forms = dict(T_form=form, T_sq_form=None)
    if Tsq is None:
        return T_tot, None, forms
    qb, qt = walls(Tsq)
    # the file's variable is X = T_tot - sh; sh and its values at the two walls
    shifts = {"total": (np.zeros_like(z), 0.0, 0.0), "total, centred": (np.full_like(z, 0.5), 0.5, 0.5),
              "perturbation": (b0, 1.0, 0.0)}
    if not form.startswith("unknown") and not isinstance(s, np.ndarray) and s != 0.0:
        shifts[f"total, offset {s:+.3g}"] = (np.full_like(z, -s), -s, -s)
    for name, (sh, sb, st) in shifts.items():
        if abs(qb - (1 - sb) ** 2) < WALL_TOL and abs(qt - (0 - st) ** 2) < WALL_TOL:
            forms["T_sq_form"] = name
            return T_tot, Tsq + 2 * sh * (T_tot - sh) + sh ** 2, forms
    forms["T_sq_form"] = f"unknown (walls {qb:.3g}, {qt:.3g})"
    return T_tot, None, forms


def gauss_span(m: int) -> float:
    """Distance between the outermost of m Gauss–Chebyshev points on a unit interval: cos(π/(2m)).

    Parameters
    ----------
    m : int
        Number of points.

    Returns
    -------
    float
    """
    return float(np.cos(np.pi / (2 * m)))


def z_span_ok(diag: dict, tol: float = 0.01) -> bool:
    """Whether a profile grid spans the unit height (within ``tol``, relative).

    Parameters
    ----------
    diag : dict
        ``profiles.json`` (``z_span``, ``z_span_expected``).
    tol : float, optional
        Relative tolerance.

    Returns
    -------
    bool
        True also when the file predates the check.
    """
    s, e = diag.get("z_span"), diag.get("z_span_expected")
    return s is None or e is None or abs(s / e - 1) <= tol


def cheb_grid(n):
    """Dedalus ChebyshevT grid (Gauss points) on z in [-1/2, 1/2], ascending.

    Parameters
    ----------
    n : int
        Number of modes (= nodes at scale 1).

    Returns
    -------
    numpy.ndarray
        Node heights relative to mid-height.
    """
    return -0.5 * np.cos(np.pi * (np.arange(n) + 0.5) / n)


def _peak_dist(fc, n=20001):
    """Distance from each wall to the maximum of ``fc`` in that half, averaged over
    the two walls.

    Parameters
    ----------
    fc : callable
        Profile as a function of z in [-1/2, 1/2].
    n : int, optional
        Points of the search grid in each half.

    Returns
    -------
    float
    """
    zb, zt = np.linspace(-0.5, 0, n), np.linspace(0, 0.5, n)
    return 0.5 * ((zb[np.argmax(fc(zb))] + 0.5) + (0.5 - zt[np.argmax(fc(zt))]))


def source(run: Path) -> tuple[Path, bool] | None:
    """Where a run's horizontal-average profiles are.

    Parameters
    ----------
    run : pathlib.Path
        Run directory.

    Returns
    -------
    tuple or None
        ``(folder, v2)``: ``horizontal_analysis/`` if it has set files; else ``analysis/`` of
        a v2 run (with ``v2`` True); else ``analysis/`` of an early v3 run, which wrote its
        profiles there (:func:`profiles_in`); None if the run has no profiles.
    """
    run = Path(run)
    if io.set_files(run / "horizontal_analysis"):
        return run / "horizontal_analysis", False
    if legacy.is_v2(run / "analysis"):
        return run / "analysis", True
    if profiles_in(run / "analysis"):
        return run / "analysis", False
    return None


def profiles_in(folder: Path) -> bool:
    """Whether a file-handler folder holds the profile tasks (:data:`TASKS`) with a z axis.

    Early v3 runs wrote the horizontal averages into ``analysis/`` with the volume
    averages, and their z grid as the task ``z_an``.

    Parameters
    ----------
    folder : pathlib.Path
        File-handler folder.

    Returns
    -------
    bool
        True if its first set with writes has every task of :data:`TASKS` with more than
        one point in its last axis.
    """
    import h5py

    for f in io.set_files(folder):
        with h5py.File(f, "r") as h:
            if "tasks" not in h or "scales/sim_time" not in h or not len(h["scales/sim_time"]):
                continue
            return all(k in h["tasks"] and h["tasks"][k].shape[-1] > 1 for k in TASKS)
    return False


def compute(run: Path, t0=0.0, t1=np.inf) -> dict:
    """Time-averaged profiles and boundary-layer diagnostics.

    Parameters
    ----------
    run : pathlib.Path
        Run directory with ``horizontal_analysis/`` (or a v2 run: see :func:`source`).
    t0, t1 : float, optional
        Averaging window.

    Returns
    -------
    dict
        Arrays ``z`` (centred, in [-1/2, 1/2]), ``T``, ``w_rms``, ``uh_rms``, ``u2``,
        ``theta_rms`` and ``nu_z`` (total heat flux, flat when converged) when the
        tasks exist; and ``diag``, the scalars written to ``profiles.json``.

    Raises
    ------
    FileNotFoundError
        If the run has no profiles (:func:`source`).
    ValueError
        With fewer than three writes in the window.
    """
    src = source(run)
    if src is None:
        raise FileNotFoundError(f"{run}: no horizontal_analysis/ and not a v2 run")
    hdir, v2 = src
    optional = OPTIONAL + (["avg_v_sq"] if v2 else [])
    t, d = io.load_series(hdir, TASKS + OPTIONAL, t0, t1, optional=optional)
    if t.size < 3:
        raise ValueError(f"{run}: only {t.size} writes after t={t0}")
    first = io.plan_reads(io.set_files(hdir), t0, t1)[0][0]   # the set the window starts in
    z = io.task_grid(hdir, "avg_T", file=first)
    if z is None and v2:
        z = legacy.z_grid(hdir, d["avg_T"].shape[-1])
    if z is None:  # older files saved z as a task
        _, zd = io.load_series(hdir, ["z_an"], t[0], t[0])
        z = np.ravel(zd["z_an"][0])
    if z.size != d["avg_T"].shape[-1]:
        raise ValueError(f"{first.name}: z grid of {z.size} points but profiles of {d['avg_T'].shape[-1]}")
    z_file = (float(z.min()), float(z.max()))
    z = z - 0.5 * (z_file[0] + z_file[1])   # centred whatever the file's convention ([0, 1] or [-1/2, 1/2])
    order = np.argsort(z)
    if v2:
        # running time integrals: the window mean is exact
        z = z[order]
        m = {k: ((v[-1] - v[0]) / (t[-1] - t[0]))[order] for k, v in d.items()}
        b = 0.5 - z                                     # conduction profile; T_tot = T + b
        if "avg_T_sq" in m:
            m["avg_T_sq"] = m["avg_T_sq"] + 2 * b * m["avg_T"] + b ** 2
        m["avg_T"] = m["avg_T"] + b
    else:
        z = z[order]
        m = {k: io.time_mean(t, v)[order] for k, v in d.items()}

    T, Tsq, forms = total_temperature(z, m["avg_T"], m.get("avg_T_sq"))
    if Tsq is None:
        m.pop("avg_T_sq", None)   # a mean square in a form not recognised would give a wrong theta_rms
    else:
        m["avg_T_sq"] = Tsq
    out = dict(z=z, T=T, w_rms=np.sqrt(m["avg_w_sq"]))
    if "avg_v_sq" in m:
        out.update(uh_rms=np.sqrt(m["avg_u_sq"] + m["avg_v_sq"]),
                   u2=m["avg_u_sq"] + m["avg_v_sq"] + m["avg_w_sq"])
    if "avg_T_sq" in m:   # fluctuations about the time- and horizontal-mean profile
        out["theta_rms"] = np.sqrt(np.maximum(m["avg_T_sq"] - T ** 2, 0))

    p = parse_run_path(run) or {}
    Ra, Pr = 10.0 ** p.get("log_ra", np.nan), 10.0 ** p.get("log_pr", np.nan)
    nz_sim = p.get("nz") or int(round(z.size / 1.5))

    # Grid points are interior Gauss nodes: differentiate/integrate the Chebyshev
    # interpolant, which is spectrally accurate and evaluates at the walls exactly.
    cheb = lambda f: Chebyshev.fit(z, f, deg=z.size - 1, domain=[-0.5, 0.5])
    Tc = cheb(T)
    dTdz = Tc.deriv()(z)
    g_bot, g_top = np.abs(Tc.deriv()(np.array([-0.5, 0.5])))
    nu_wall = 0.5 * (g_bot + g_top)
    bl = dict(delta_T=0.5 / nu_wall)                     # tangent at wall meets T = 1/2: 1/(2 Nu)
    uh = {}
    if "uh_rms" in out:
        uc = cheb(out["uh_rms"])
        u_slope = np.abs(uc.deriv()(np.array([-0.5, 0.5]))).mean()
        bl.update(delta_u=_peak_dist(uc),                  # wall to peak of horizontal rms velocity
                  delta_u_slope=out["uh_rms"].max() / u_slope)  # tangent at wall meets the peak value
        uh = dict(uh_peak=float(out["uh_rms"].max()), u_wall_slope=float(u_slope),
                  Re_rms=float((Ra / Pr) ** 0.5 * np.sqrt(cheb(out["u2"]).integ(lbnd=-0.5)(0.5))))
    if "theta_rms" in out:
        bl["delta_T_rms"] = _peak_dist(cheb(out["theta_rms"]))
    zs = cheb_grid(nz_sim)
    nodes = {f"n_{k}": int(np.sum(zs + 0.5 < v)) if np.isfinite(v) else None   # nodes in the bottom layer
             for k, v in bl.items()}

    diag = dict(Ra=Ra, Pr=Pr, nz=nz_sim, t0=float(t[0]), t1=float(t[-1]), n_writes=int(t.size),
                z_file=z_file, z_span=float(z[-1] - z[0]), z_span_expected=gauss_span(z.size), **forms,
                Nu_wall_bot=float(g_bot), Nu_wall_top=float(g_top), **uh,
                **{k: float(v) for k, v in bl.items()}, **nodes)
    if "havg_wT" in m:
        out["nu_z"] = (Ra * Pr) ** 0.5 * m["havg_wT"] - dTdz   # total heat flux; flat when converged
        diag["Nu_flux_mean"] = float(np.mean(out["nu_z"]))
        diag["Nu_flux_spread_pct"] = float(100 * np.ptp(out["nu_z"]) / np.mean(out["nu_z"]))
    out["diag"] = diag
    return out


def figure(prof: dict):
    """Profile figure: one panel per profile (a page of ``integrity.pdf``).

    Parameters
    ----------
    prof : dict
        Output of :func:`compute`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt
    from rbc import style

    style.use("diag")
    S = style.SYM
    panels = [(k, lab) for k, lab in (
        ("T", r"$\overline{T}$"),
        ("w_rms", r"$\sqrt{\overline{w^2}}$"),
        ("uh_rms", r"$\sqrt{\overline{u^2+v^2}}$"),
        ("u2", r"$\overline{u^2+v^2+w^2}$"),
    ) if k in prof]
    if "theta_rms" in prof:
        panels.insert(1, ("theta_rms", r"$\theta_{\rm rms}$"))
    if "nu_z" in prof:
        prof = dict(prof, nu_dev=100 * (prof["nu_z"] / prof["diag"]["Nu_flux_mean"] - 1))
        panels.append(("nu_dev", r"$Nu(z)/\langle Nu\rangle_z - 1$ (\%)"))
    fig, axes = plt.subplots(1, len(panels), figsize=(3.2 * len(panels), 4.2), sharey=True)
    for ax, (k, lab) in zip(axes, panels):
        ax.plot(prof[k], prof["z"])
        ax.set_xlabel(lab)
    axes[0].set_ylabel(S["z"])
    axes[0].set_ylim(-0.5, 0.5)
    axes[0].set_xlim(0, 1)
    dg = prof["diag"]
    if "nu_z" in prof:
        axes[-1].axvline(0, color="0.5", lw=0.8, ls="--")
        axes[-1].set_title(rf"$\langle Nu\rangle_z={dg['Nu_flux_mean']:.5g}$")
    title = (f"$t\\in[{dg['t0']:.1f},{dg['t1']:.1f}]$, "
             f"$\\delta_T={dg['delta_T']:.4f}$ ({dg['n_delta_T']} nodes)")
    if "delta_u" in dg:
        title += f", $\\delta_u={dg['delta_u']:.4f}$ ({dg['n_delta_u']} nodes), $Re={dg['Re_rms']:.4g}$"
    fig.suptitle(title)
    return fig


def bl_figure(prof: dict):
    """How the viscous layer and its node count are found (a page of ``integrity.pdf``).

    The horizontal rms velocity against distance from each wall (bottom solid, top
    dashed; the Chebyshev interpolant the derivatives come from): the wall tangent of slope ``u_wall_slope`` (mean of the two walls) up to
    the peak value ``uh_peak``, where it defines ``delta_u_slope``; the distance
    ``delta_u`` to the peak; and the Chebyshev nodes of the simulation grid as circles
    just right of the axis, filled inside ``delta_u_slope``. Up to twice the larger
    thickness. The thicknesses are means over the two walls.

    Parameters
    ----------
    prof : dict
        Output of :func:`compute`, with ``uh_rms``.

    Returns
    -------
    matplotlib.figure.Figure or None
        None without the horizontal velocity.
    """
    import matplotlib.pyplot as plt
    from rbc import style

    dg = prof["diag"]
    if "uh_rms" not in prof or not np.isfinite(dg.get("delta_u_slope", np.nan)):
        return None
    style.use("diag")
    z = prof["z"]
    uc = Chebyshev.fit(z, prof["uh_rms"], deg=z.size - 1, domain=[-0.5, 0.5])
    du, ds, peak, slope = dg["delta_u"], dg["delta_u_slope"], dg["uh_peak"], dg["u_wall_slope"]
    top = min(0.5, 2 * max(du, ds))
    d = np.linspace(0, top, 2001)
    fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
    ax.plot(uc(-0.5 + d), d, color="C0", lw=1.3, label="bottom wall")
    ax.plot(uc(0.5 - d), d, color="C0", lw=1.3, ls="--", label="top wall")
    ax.plot([0, peak], [0, peak / slope], color="C3", lw=1, label="wall tangent (mean slope)")
    ax.axvline(peak, color="0.5", lw=0.8, ls=":", label=f"peak {peak:.4g}")
    ax.axhline(ds, color="C3", lw=1, ls="-.", label=rf"$\delta_u$ (slope) $= {ds:.4f}$")
    ax.axhline(du, color="C2", lw=1, ls="--", label=rf"$\delta_u$ (peak) $= {du:.4f}$")
    nodes = cheb_grid(int(dg["nz"])) + 0.5
    nodes = nodes[nodes <= top]
    inside = nodes < ds
    xmax = 1.1 * max(peak, float(np.max(uc(-0.5 + d))), float(np.max(uc(0.5 - d))))
    xn = 0.015 * xmax
    ax.plot(np.full(inside.sum(), xn), nodes[inside], "o", color="k", ms=4,
            label=f"{int(inside.sum())} nodes inside (slope)")
    ax.plot(np.full((~inside).sum(), xn), nodes[~inside], "o", mfc="none", mec="0.5", ms=4, label="other nodes")
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, top)
    ax.set_xlabel(r"$\sqrt{\overline{u^2+v^2}}$")
    ax.set_ylabel("distance from the wall")
    ax.set_title(f"Viscous boundary layer, $N_z = {int(dg['nz'])}$ (circles: Chebyshev nodes)")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    return fig


def plot(prof: dict, path: Path) -> None:
    """Write :func:`figure` to ``path`` (``outputs/profiles.pdf`` from the command line).

    Parameters
    ----------
    prof : dict
        Output of :func:`compute`.
    path : pathlib.Path
        File to write.
    """
    import matplotlib.pyplot as plt

    fig = figure(prof)
    fig.savefig(path)
    plt.close(fig)


def get_parser() -> argparse.ArgumentParser:
    """Command-line options.

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.analysis.profiles",
                                description="Time-averaged horizontal profiles and boundary layers.")
    p.add_argument("run", type=Path, help="run directory")
    p.add_argument("--t0", "--time", type=float, default=0.0, dest="t0", help="start of the averaging window")
    p.add_argument("--t1", type=float, default=np.inf, help="end of the averaging window")
    p.add_argument("--no-plot", action="store_true", help="skip outputs/profiles.pdf")
    return p


def main(argv=None) -> None:
    """Compute and write one run's profiles.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    run = a.run.resolve()
    prof = compute(run, a.t0, a.t1)
    out = run / "outputs"
    out.mkdir(exist_ok=True)
    np.savez(out / "profiles.npz", **{k: v for k, v in prof.items() if k != "diag"})
    (out / "profiles.json").write_text(json.dumps(prof["diag"], indent=1))
    if not a.no_plot:
        plot(prof, out / "profiles.pdf")
    print(json.dumps(prof["diag"], indent=1))


if __name__ == "__main__":
    main()
