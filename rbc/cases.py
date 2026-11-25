"""Parameter registry and naming conventions shared by every script.

``data/cases.csv`` (edited by hand and kept in git, one row per (dim, Ra, Pr) point) says
what *should* exist and its status. ``results.csv`` (written by :mod:`rbc.collect` at the
top of the run tree, one row per run directory) holds the computed numbers. They join on
``(dim, log_ra, log_pr)``.

Everything is keyed by log10 exponents on exact half-decades, never by floats like
3.16e-3 or by folder strings like ``pr3e-3``.

Locations: the run tree is ``$RBC_RUNS``, else ``$SCRATCH/ollie_rb_data/3d``, and
``results.csv`` sits at its top. ``cases.csv`` is in ``data/`` in the repository. Setting
``$RBC_DATA`` points both tables at that directory instead (the documentation's example
gallery uses this for synthetic data); every figure also takes ``--results``.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

from rbc.naming import CODE_RE, SAFETY_RE, STEPPER_RE

#: Slices are labelled by their Pr at Ra = 10**RA_REF.
RA_REF = 5.0
#: Directory holding ``cases.csv`` (and ``results.csv`` too when ``$RBC_DATA`` is set).
DATA_DIR = Path(os.environ.get("RBC_DATA", Path(__file__).resolve().parents[1] / "data"))
CASES_CSV = DATA_DIR / "cases.csv"
#: Top of the run tree (``ra*/pr*/<label>``).
RUN_ROOT = Path(os.environ.get("RBC_RUNS") or Path(os.environ.get("SCRATCH", ".")) / "ollie_rb_data" / "3d")
RESULTS_CSV = (DATA_DIR if "RBC_DATA" in os.environ else RUN_ROOT) / "results.csv"

#: Allowed values of the ``status`` column of ``cases.csv``.
STATUSES = ("finished", "running", "planned")

#: Slice slopes a in Pr = Pr_0 (Ra / 10**RA_REF)**a.
FAMILIES = (-0.5, -1.0)


def slice_c(log_ra, log_pr, a=-0.5):
    """Label of the slice through a point: c = log10 Pr_0.

    Along Pr = Pr_0 (Ra / 10**RA_REF)**a, the quantity log10 Pr - a (log10 Ra - RA_REF)
    is constant; it is rounded to the nearest half-decade.

    Parameters
    ----------
    log_ra, log_pr : float or array_like
        log10 Ra and log10 Pr of the point(s).
    a : float, optional
        Slice slope (-0.5 for Pr ∝ Ra^-1/2, -1.0 for Pr ∝ Ra^-1).

    Returns
    -------
    numpy.ndarray or float
        c for each point.
    """
    return np.round((np.asarray(log_pr) - a * (np.asarray(log_ra) - RA_REF)) * 2) / 2


def slices(df: pd.DataFrame, a=-0.5, min_points=3) -> dict[float, pd.DataFrame]:
    """All slices of slope ``a`` present in a table.

    Parameters
    ----------
    df : pandas.DataFrame
        Rows with ``log_ra`` and ``log_pr`` columns (cases or results).
    a : float, optional
        Slice slope.
    min_points : int, optional
        A slice needs at least this many distinct Ra values to be returned.

    Returns
    -------
    dict
        c = log10 Pr_0 -> the rows on that slice, sorted by Ra; largest c first.
    """
    c = slice_c(df["log_ra"], df["log_pr"], a)
    out = {}
    for cv in sorted(set(c), reverse=True):
        g = df[c == cv].sort_values("log_ra")
        if g["log_ra"].nunique() >= min_points:
            out[float(cv)] = g
    return out


def half_decade(x: float) -> float:
    """log10 of a folder value, rounded to the nearest half-decade.

    Parameters
    ----------
    x : float or str
        Value as in a folder name, e.g. ``3e-3``.

    Returns
    -------
    float
        e.g. -2.5.
    """
    return round(np.log10(float(x)) * 2) / 2


def folder_value(e: float) -> str:
    """Folder-name form of a half-decade exponent (inverse of :func:`half_decade`).

    Parameters
    ----------
    e : float
        log10 of the value, a multiple of 0.5.

    Returns
    -------
    str
        e.g. ``-2.5 -> '3e-3'``, ``8 -> '1e8'``.
    """
    e = float(e)
    k = int(np.floor(e))
    mant = 1 if e == k else 3
    return f"{mant}e{k}"


_RUN_RE = re.compile(r"ra(?P<ra>[\d.]+e[-+]?\d+)/pr(?P<pr>[\d.]+e[-+]?\d+)/(?P<res>[^/]+)")


def parse_label(res: str) -> dict:
    """Resolution and variant encoded in a run label.

    The label is ``<N_z>[_<N_x>]_Gam<Lx>_<Ly>[_<stepper>][_safety<k>]``:

    * ``192_Gam2_2``: N_z = 192, N_x = N_y = 2 N_z (not written), Γ = (2, 2);
    * ``192_384_Gam2_2``: N_x = N_y = 384 given explicitly;
    * ``192_Gam2_2_rk443``: the RK443 timestepper instead of the default;
    * ``192_Gam2_2_safety2``: the CFL safety factor divided by 2;
    * ``48_Gam2_2_v2``: made with the Dedalus v2 scripts (:mod:`rbc.legacy`).

    The suffixes may come in any order. Labels without ``Gam`` (``288_512``) give N_z and
    N_x from their first two numbers. Any other suffix is kept in ``tags``.

    Parameters
    ----------
    res : str
        The label (last part of the run path).

    Returns
    -------
    dict
        ``nz``, ``nx`` (None unless written), ``stepper`` (upper case, None if not in the
        label), ``safety_div`` (None if not in the label), ``code`` (``"v2"`` or ``"v3"``),
        ``tags`` (other suffixes),
        ``variant`` (the suffixes joined by ``_``, ``""`` for a baseline run) and
        ``base`` (the label without them).
    """
    tokens = res.split("_")
    gam = next((i for i, t in enumerate(tokens) if t.lower().startswith("gam")), None)
    if gam is None:
        nums = [int(t) for t in tokens if t.isdigit()]
        return dict(nz=nums[0] if nums else None, nx=nums[1] if len(nums) > 1 else None,
                    stepper=None, safety_div=None, code="v3", tags=[], variant="", base=res)
    head = [int(t) for t in tokens[:gam] if t.isdigit()]
    n_box = 2 if gam + 1 < len(tokens) and tokens[gam + 1].replace(".", "").isdigit() else 1
    suffix = tokens[gam + n_box:]
    stepper = safety = None
    code = "v3"
    tags = []
    for t in suffix:
        if STEPPER_RE.match(t):
            stepper = t.upper()
        elif (m := SAFETY_RE.match(t)):
            safety = float(m["div"].replace("p", "."))
        elif CODE_RE.match(t):
            code = t.lower()
        else:
            tags.append(t)
    return dict(nz=head[0] if head else None, nx=head[1] if len(head) > 1 else None,
                stepper=stepper, safety_div=safety, code=code, tags=tags, variant="_".join(suffix),
                base="_".join(tokens[:gam + n_box]))


def parse_run_path(path) -> dict | None:
    """Parameters encoded in a run directory's path.

    Parameters
    ----------
    path : str or pathlib.Path
        e.g. ``.../3d/ra1e8/pr3e-3/384_Gam2_2_rk443``.

    Returns
    -------
    dict or None
        ``dim`` (2 if ``/2d/`` is in the path, else 3), ``log_ra``, ``log_pr``,
        ``label`` and the fields of :func:`parse_label`; None if the path does not match.
    """
    p = Path(path).as_posix()
    m = _RUN_RE.search(p)
    if not m:
        return None
    dim = 2 if "/2d/" in p else 3
    return dict(dim=dim, log_ra=half_decade(m["ra"]), log_pr=half_decade(m["pr"]),
                label=m["res"], **parse_label(m["res"]))


def read_params(run) -> dict:
    """The ``export NAME=value`` settings of a run's ``params.conf``.

    Shell arithmetic of the form ``$((RES_Z * 2))`` is evaluated with the values read so
    far; other references to variables are left as text.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.

    Returns
    -------
    dict
        Name -> value (str), empty if there is no ``params.conf``.
    """
    conf = Path(run) / "params.conf"
    if not conf.exists():
        return {}
    out = {}
    for line in conf.read_text().splitlines():
        m = re.match(r"^\s*export\s+(\w+)=(\"[^\"]*\"|'[^']*'|\$\(\([^)]*\)\)|\S*)", line)
        if not m:
            continue
        v = m.group(2).strip("\"'")
        a = re.fullmatch(r"\$\(\((.*)\)\)", v)
        if a:
            expr = re.sub(r"\$?\{?([A-Za-z_]\w*)\}?", lambda k: out.get(k.group(1), "x"), a.group(1))
            if re.fullmatch(r"[\d\s+\-*/()]+", expr):
                v = str(int(eval(expr.replace("/", "//"))))
        out[m.group(1)] = v
    return out


#: Defaults of the simulation when params.conf does not say (sim/rayleigh_benard.py).
DEFAULT_STEPPER = "RK222"


def run_config(run) -> dict:
    """Resolution, timestepper and CFL safety factor of a run.

    ``params.conf`` is what the run used, so it wins; the label (:func:`parse_label`)
    fills in what it does not say. Disagreements are listed in ``mismatch``.

    Parameters
    ----------
    run : str or pathlib.Path
        Run directory.

    Returns
    -------
    dict
        ``nz``, ``nx``, ``stepper``, ``safety`` (the CFL safety factor, None if unknown),
        ``safety_div``, ``code`` and ``variant`` from the label, and ``mismatch`` (list of str).
    """
    lab = parse_run_path(run) or parse_label(Path(run).name)
    prm = read_params(run)
    num = lambda k: float(prm[k]) if re.fullmatch(r"[-+\d.eE]+", prm.get(k, "")) else None
    nz = int(num("RES_Z")) if num("RES_Z") else lab["nz"]
    nx = int(num("RES_HOR")) if num("RES_HOR") else lab["nx"]
    stepper = (prm.get("STEPPER") or lab["stepper"] or DEFAULT_STEPPER).upper()
    safety = num("CFL_SAFETY")
    mismatch = []
    if lab["nz"] and nz and lab["nz"] != nz:
        mismatch.append(f"label N_z {lab['nz']} but params.conf RES_Z {nz}")
    if lab["nx"] and nx and lab["nx"] != nx:
        mismatch.append(f"label N_x {lab['nx']} but params.conf RES_HOR {nx}")
    if lab["stepper"] and lab["stepper"] != stepper:
        mismatch.append(f"label stepper {lab['stepper']} but params.conf STEPPER {stepper}")
    return dict(nz=nz, nx=nx, stepper=stepper, safety=safety, safety_div=lab["safety_div"],
                code=lab.get("code", "v3"), variant=lab["variant"], mismatch=mismatch)


def load_cases(path: Path | str = CASES_CSV, dim: int | None = None) -> pd.DataFrame:
    """Read and validate ``cases.csv``.

    Parameters
    ----------
    path : str or pathlib.Path, optional
        The registry file. Lines starting with ``#`` are comments.
    dim : int, optional
        Keep only this dimension.

    Returns
    -------
    pandas.DataFrame
        The registry with ``res_check`` as bool and added columns ``c`` (slice label for
        a = -1/2), ``Ra`` and ``Pr``.

    Raises
    ------
    ValueError
        On an unknown status or a duplicated (dim, Ra, Pr) point.
    """
    df = pd.read_csv(path, comment="#", skipinitialspace=True)
    df.columns = df.columns.str.strip()
    df["status"] = df["status"].str.strip().str.lower()
    bad = set(df["status"]) - set(STATUSES)
    if bad:
        raise ValueError(f"{path}: unknown status {bad}; use one of {STATUSES}")
    df["res_check"] = df["res_check"].fillna(0).astype(bool)
    df["c"] = slice_c(df["log_ra"], df["log_pr"])
    df["Ra"] = 10.0 ** df["log_ra"]
    df["Pr"] = 10.0 ** df["log_pr"]
    if df.duplicated(["dim", "log_ra", "log_pr"]).any():
        dup = df[df.duplicated(["dim", "log_ra", "log_pr"], keep=False)]
        raise ValueError(f"{path}: duplicate parameter points\n{dup}")
    return df if dim is None else df[df["dim"] == dim].reset_index(drop=True)


#: Column names accepted for the three columns of a simple results file.
SIMPLE_COLUMNS = {"ra": "Ra", "pr": "Pr", "nusselt": "Nu", "nu": "Nu"}


def _first_row_is_header(path: Path | str) -> bool:
    """Whether the first non-comment line of a CSV contains non-numeric fields."""
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                try:
                    [float(v) for v in line.split(",") if v.strip()]
                    return False
                except ValueError:
                    return True
    return False


def is_simple_results(path: Path | str) -> bool:
    """Whether a results file is the simple three-column ``Ra,Pr,Nusselt`` format.

    A file counts as simple if it has exactly three columns and either no header or a
    header of the names in :data:`SIMPLE_COLUMNS` (any case).

    Parameters
    ----------
    path : str or pathlib.Path
        The file.

    Returns
    -------
    bool
    """
    if not _first_row_is_header(path):
        return pd.read_csv(path, header=None, comment="#", nrows=1).shape[1] == 3
    cols = [c.strip().lower() for c in pd.read_csv(path, comment="#", nrows=0).columns]
    return len(cols) == 3 and all(c in SIMPLE_COLUMNS for c in cols)


def _snap_half_decade(logv: np.ndarray, name: str, tol: float = 0.05) -> np.ndarray:
    """Round log10 values to the nearest half-decade when within ``tol`` of it, so that
    3e-3 and 3.16e-3 both become -2.5; values further away are kept and reported."""
    snapped = np.round(logv * 2) / 2
    off = np.abs(logv - snapped) > tol
    if off.any():
        print(f"note: {off.sum()} {name} value(s) are not on half-decades and are kept as given: "
              f"{sorted({float(v) for v in np.round(10 ** logv[off], 6)})}")
    return np.where(off, logv, snapped)


def read_simple_results(path: Path | str, dim: int = 3) -> pd.DataFrame:
    """Read a three-column ``Ra,Pr,Nusselt`` file into the ``results.csv`` layout.

    The columns are Ra, Pr and Nu, in that order, with or without a header line. Values
    are the numbers themselves (1e5, 0.01); if every Ra is below 100, all values are taken
    as log10 instead (convection needs Ra > 1708, so this is unambiguous). log10 Ra and
    log10 Pr within 0.05 of a half-decade are rounded to it. Every point is treated as a
    finished production run; there are no standard errors, so fits are unweighted.

    Parameters
    ----------
    path : str or pathlib.Path
        The file.
    dim : int, optional
        Dimension assigned to every row.

    Returns
    -------
    pandas.DataFrame
        Columns ``dim, log_ra, log_pr, Ra, Pr, Nu, status, res_check, production``.

    Raises
    ------
    ValueError
        On non-positive or missing values, or a (Ra, Pr) point given twice.
    """
    header = _first_row_is_header(path)
    raw = pd.read_csv(path, comment="#", header=0 if header else None, skipinitialspace=True)
    if header:
        raw.columns = [SIMPLE_COLUMNS[c.strip().lower()] for c in raw.columns]
        raw = raw[["Ra", "Pr", "Nu"]]
    else:
        raw.columns = ["Ra", "Pr", "Nu"]
    raw = raw.apply(pd.to_numeric, errors="coerce")
    bad = raw.isna().any(axis=1)
    if bad.any():
        raise ValueError(f"{path}: non-numeric or missing values in rows {list(raw.index[bad] + 1 + header)}")
    ra, pr = raw["Ra"].to_numpy(float), raw["Pr"].to_numpy(float)
    if (ra < 100).all():
        print(f"note: every Ra in {path} is below 100, so Ra and Pr are read as log10 values")
        lra, lpr = ra, pr
    else:
        if (ra <= 0).any() or (pr <= 0).any():
            raise ValueError(f"{path}: Ra and Pr must be positive")
        lra, lpr = np.log10(ra), np.log10(pr)
    df = pd.DataFrame(dict(dim=dim, log_ra=_snap_half_decade(lra, "Ra"), log_pr=_snap_half_decade(lpr, "Pr"),
                           Nu=raw["Nu"].to_numpy(float)))
    dup = df.duplicated(["log_ra", "log_pr"], keep=False)
    if dup.any():
        raise ValueError(f"{path}: these (log10 Ra, log10 Pr) points appear more than once; keep one row each:\n"
                         f"{df.loc[dup, ['log_ra', 'log_pr', 'Nu']].to_string()}")
    df["Ra"], df["Pr"] = 10.0 ** df["log_ra"], 10.0 ** df["log_pr"]
    df["status"], df["res_check"], df["production"] = "finished", False, True
    print(f"read {len(df)} points from simple results file {path}")
    return df


def load_results(path: Path | str = RESULTS_CSV, dim: int | None = 3, production=True,
                 converged_only=False) -> pd.DataFrame:
    """Read ``results.csv`` and join the status columns of ``cases.csv``.

    A three-column ``Ra,Pr,Nusselt`` file is also accepted and detected automatically
    (:func:`read_simple_results`); its points are all treated as finished, and
    ``cases.csv`` is not consulted.

    Parameters
    ----------
    path : str or pathlib.Path, optional
        The results table.
    dim : int or None, optional
        Keep only this dimension (None: all).
    production : bool, optional
        Keep only the production run of each point (see :func:`rbc.collect.mark_production`).
    converged_only : bool, optional
        Keep only converged rows (:func:`is_converged`).

    Returns
    -------
    pandas.DataFrame
        Rows with added ``Ra``, ``Pr``, and, when ``cases.csv`` exists, ``status`` and
        ``res_check``. A table with its own ``status`` column (``results_running.csv``,
        :func:`rbc.collect.running_table`) keeps it, and only ``res_check`` is joined.
    """
    if is_simple_results(path):
        return read_simple_results(path, dim if dim is not None else 3)
    df = pd.read_csv(path)
    if dim is not None:
        df = df[df["dim"] == dim]
    if production and "production" in df:
        df = df[df["production"].astype(bool)]
    if converged_only:
        df = df[df.apply(is_converged, axis=1)] if len(df) else df
    df = df.copy()
    df["Ra"], df["Pr"] = 10.0 ** df["log_ra"], 10.0 ** df["log_pr"]
    if CASES_CSV.exists():
        c = load_cases()[["dim", "log_ra", "log_pr", "status", "res_check"]]
        if "status" in df:
            c = c.drop(columns="status")
        df = df.merge(c, on=["dim", "log_ra", "log_pr"], how="left")
    return df.reset_index(drop=True)


def require_columns(df: pd.DataFrame, cols, what: str) -> None:
    """Stop with a clear message if a figure needs columns the results do not have.

    Parameters
    ----------
    df : pandas.DataFrame
        Loaded results.
    cols : iterable of str
        Needed columns.
    what : str
        Name of the figure, for the message.

    Raises
    ------
    SystemExit
        If any column is missing.
    """
    missing = [c for c in cols if c not in df]
    if missing:
        raise SystemExit(f"{what} needs {', '.join(missing)}, which these results do not have "
                         "(a simple Ra,Pr,Nusselt file only supports the Nu figures)")

def is_converged(r) -> bool:
    """Whether a run counts as converged: ``converged_stat`` true.

    The thirds-within-1% rule (``converged``) is reported but does not decide. A run whose
    ``nusselt.json`` predates ``converged_stat`` counts as not converged until it is
    recomputed.

    Parameters
    ----------
    r : dict or pandas.Series
        A ``results.csv`` row or a ``nusselt.json``.

    Returns
    -------
    bool
    """
    v = r.get("converged_stat")
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return False
    return str(v).strip().lower() in ("true", "1", "1.0")


def missing_rows(df: pd.DataFrame, cases: pd.DataFrame) -> list[str]:
    """``cases.csv`` lines for points with production results but no row, ready to paste.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows with ``production``.
    cases : pandas.DataFrame
        The registry (:func:`load_cases`).

    Returns
    -------
    list of str
        One line per missing point: status ``finished`` if its production run is converged
        (:func:`is_converged`), else ``running``; ``res_check`` 0.
    """
    have = set(zip(cases["dim"], cases["log_ra"], cases["log_pr"]))
    prod = df[df["production"].astype(bool)].sort_values(["dim", "log_ra", "log_pr"])
    out = []
    for _, r in prod.iterrows():
        if (r["dim"], r["log_ra"], r["log_pr"]) in have:
            continue
        st = "finished" if is_converged(r) else "running"
        out.append(f"{r['dim']:g},   {r['log_ra']:g},      {r['log_pr']:.1f},    {st + ',':<9} 0,        ,")
    return out


def status_table(results: Path | str = RESULTS_CSV, cases_path: Path | str = CASES_CSV) -> str:
    """One line per point: registry status, study, production run, convergence and criteria.

    Parameters
    ----------
    results : str or pathlib.Path, optional
        ``results.csv`` (all runs); ``criteria.json`` is read from the same folder.
    cases_path : str or pathlib.Path, optional
        ``cases.csv``.

    Returns
    -------
    str
        The table, then the points with results but no row in ``cases.csv`` (as lines to
        paste) and the registered points without results.
    """
    import json

    df = pd.read_csv(results)
    cases = load_cases(cases_path)
    cj = Path(results).parent / "criteria.json"
    flags = {}
    if cj.exists():
        rec = json.loads(cj.read_text())
        for s in rec.get("studies", []):
            flags[(s["dim"], s["log_ra"], s["log_pr"])] = "; ".join(s.get("flags", []))
        for point, why in rec.get("unusable", []):
            k = tuple(float(v) for v in point.split(","))
            flags[k] = f"not usable: {why}"
    prod = df[df["production"].astype(bool)]
    keys = sorted(set(zip(prod["dim"], prod["log_ra"], prod["log_pr"]))
                  | set(zip(cases["dim"], cases["log_ra"], cases["log_pr"])))
    g = lambda v, f: "-" if v is None or (isinstance(v, float) and np.isnan(v)) else format(v, f)
    L = [f"{'dim':>3} {'log Ra':>6} {'log Pr':>6}  {'cases.csv':<17}{'study':<6}{'production run':<20}"
         f"{'conv':<6}{'1%':<6}{'criteria':<9}{'margin':>7}{'N_z min':>8}{'N_x min':>8}  study flags"]
    for k in keys:
        c = cases[(cases["dim"] == k[0]) & (cases["log_ra"] == k[1]) & (cases["log_pr"] == k[2])]
        p = prod[(prod["dim"] == k[0]) & (prod["log_ra"] == k[1]) & (prod["log_pr"] == k[2])]
        st = c["status"].iloc[0] if len(c) else "not in cases.csv"
        study = "yes" if len(c) and bool(c["res_check"].iloc[0]) else ""
        if len(p):
            r = p.iloc[0]
            cp = r.get("crit_pass")
            crit = "-" if cp is None or pd.isna(cp) else ("pass" if str(cp).lower() == "true" else "FAIL")
            one = r.get("converged")
            run = [r["label"], "yes" if is_converged(r) else "no",
                   "-" if one is None or pd.isna(one) else ("yes" if str(one).lower() == "true" else "no"),
                   crit, g(r.get("crit_margin"), ".2f"), g(r.get("crit_nz_min"), ".0f"),
                   g(r.get("crit_nx_min"), ".0f")]
        else:
            run = ["(no results)", "", "", "", "", "", ""]
        L.append(f"{k[0]:>3g} {k[1]:>6g} {k[2]:>6g}  {st:<17}{study:<6}{run[0]:<20}{run[1]:<6}{run[2]:<6}"
                 f"{run[3]:<9}{run[4]:>7}{run[5]:>8}{run[6]:>8}  {flags.get(k, '')}")
    miss = missing_rows(df, cases)
    if miss:
        L += ["", "Results but no row in cases.csv (paste into data/cases.csv, then adjust):"] + ["  " + m for m in miss]
    return "\n".join(L) + "\n"


def main(argv=None) -> None:
    """Command line: ``python -m rbc.cases status [--results R] [--cases C]``.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    print(status_table(a.results, a.cases), end="")


def get_parser():
    """Command-line options of :func:`main`.

    Returns
    -------
    argparse.ArgumentParser
    """
    import argparse

    p = argparse.ArgumentParser(prog="python -m rbc.cases", description="Status of every point: cases.csv, "
                                "production run, convergence and resolution criteria.")
    p.add_argument("command", choices=["status"])
    p.add_argument("--results", type=Path, default=RESULTS_CSV, help="results.csv (default: top of the run tree)")
    p.add_argument("--cases", type=Path, default=CASES_CSV, help="cases.csv (default: data/cases.csv)")
    return p


if __name__ == "__main__":
    main()
