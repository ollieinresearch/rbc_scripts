"""Shared output helpers for the R9 test: folders, JSON, text, figure style and colours.

Every step writes ``out/<step>.txt`` (read first), ``out/<step>.json`` and, where there is
a table, ``out/<step>*.csv``; figures go to ``figures/`` as PDF and PNG.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
#: Default output folders (overridden by ``run_all --out``).
OUT = HERE / "out"
FIG = HERE / "figures"
#: Fixed seed for every bootstrap and Monte Carlo draw.
SEED = 0


def set_out(out: Path) -> None:
    """Point every step at one output folder (``out`` for tables, ``out/../figures``).

    Parameters
    ----------
    out : pathlib.Path
        Folder for tables and text.
    """
    global OUT, FIG
    OUT = Path(out)
    FIG = OUT.parent / "figures"
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)


def _clean(v):
    """JSON-safe copy: NaN and inf become None, numpy scalars become Python ones."""
    if isinstance(v, dict):
        return {str(k): _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if isinstance(v, np.ndarray):
        return [_clean(x) for x in v.tolist()]
    if isinstance(v, (np.floating, float)):
        f = float(v)
        return None if not math.isfinite(f) else f
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if isinstance(v, Path):
        return str(v)
    return v


def write_json(name: str, obj) -> Path:
    """Write ``out/<name>.json``.

    Parameters
    ----------
    name : str
        Step name.
    obj : dict
        Content (NaN written as null).

    Returns
    -------
    pathlib.Path
    """
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / f"{name}.json"
    p.write_text(json.dumps(_clean(obj), indent=1))
    return p


def write_text(name: str, lines: list[str]) -> Path:
    """Write ``out/<name>.txt`` and echo it to stdout.

    Parameters
    ----------
    name : str
        Step name.
    lines : list of str
        Text lines.

    Returns
    -------
    pathlib.Path
    """
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / f"{name}.txt"
    text = "\n".join(lines) + "\n"
    p.write_text(text)
    print(text)
    return p


def write_csv(name: str, df) -> Path:
    """Write ``out/<name>.csv`` (pandas DataFrame, no index).

    Parameters
    ----------
    name : str
        File stem.
    df : pandas.DataFrame
        Table.

    Returns
    -------
    pathlib.Path
    """
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / f"{name}.csv"
    df.to_csv(p, index=False, float_format="%.6g")
    return p


def use_style() -> None:
    """The repository's diagnostic figure style, with plain-text labels (no LaTeX)."""
    import matplotlib
    matplotlib.use("Agg")
    from rbc import style
    style.use("diag", usetex=False)


def save(fig, name: str) -> Path:
    """Save a figure as ``figures/<name>.pdf`` and ``.png``.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure.
    name : str
        File stem.

    Returns
    -------
    pathlib.Path
        The PDF path.
    """
    from rbc import style
    return style.save(fig, FIG / name, png=True)


def study_cost(log_ra: float, log_pr: float) -> float:
    """Expense proxy used only to order colours: higher Ra and lower Pr cost more.

    Uses the project's resolution rule of thumb (resolution doubles per decade of Ra and per
    decade of Pr decrease), so cost ~ N^4 ~ 16^(log Ra - log Pr). Only the order matters.

    Parameters
    ----------
    log_ra, log_pr : float
        Parameter point.

    Returns
    -------
    float
    """
    return float(log_ra - log_pr)


def study_colours(points) -> dict:
    """ROYGBIV colours of parameter points by expense, red cheapest.

    Parameters
    ----------
    points : iterable of tuple
        ``(log_ra, log_pr)`` pairs.

    Returns
    -------
    dict
        Point -> hex colour.
    """
    from rbc import style
    pts = sorted(set(points), key=lambda p: (study_cost(*p), p[0]))
    cols = style.ranked_colours(len(pts))
    return dict(zip(pts, cols))


def fmt(v, f: str = ".4g") -> str:
    """Number as text, ``-`` for NaN or None."""
    if v is None:
        return "-"
    try:
        if not np.isfinite(v):
            return "-"
    except TypeError:
        return str(v)
    return format(v, f)
