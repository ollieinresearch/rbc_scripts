"""Naming rules for run folders, in one place.

``ra<Ra>/pr<Pr>/<label>``, with the label ``<N_z>[_<N_x>]_Gam<Lx>_<Ly>[_<suffix>...]``
(or the older ``<N_z>_<N_x>``), each suffix a timestepper (``rk443``, ``sbdf2``, ...), a
CFL safety divisor (``safety2``, ``safety1p5``) or the code version (``v2``: a run made with
the pre-2025 Dedalus v2 scripts, whose analysis tasks are time integrals; see
:mod:`rbc.legacy`). Used by :func:`rbc.cases.parse_label` to
read a label and by :func:`conforming` (so :mod:`rbc.collect` and :mod:`rbc.archive`) to
decide what counts as a run. Standard library only, so that :mod:`rbc.archive` runs
without the simulation environment.

A new kind of variant suffix goes into :data:`STEPPER_RE` or a new pattern here, and
:data:`VARIANT_RES`; nothing else needs changing.
"""
from __future__ import annotations

import re

#: Timestepper suffixes.
STEPPER_RE = re.compile(r"^(rk\d+|rksmr|sbdf\d|cnab\d|mcnab\d|cnlf\d)$", re.I)
#: CFL safety suffix: the safety factor divided by ``div`` (``p`` for a decimal point).
SAFETY_RE = re.compile(r"^safety(?P<div>\d+(?:p\d+)?)$", re.I)
#: Code-version suffix: ``v2`` for runs made with the Dedalus v2 scripts.
CODE_RE = re.compile(r"^v2$", re.I)
#: Every suffix allowed in a conforming label.
VARIANT_RES = (STEPPER_RE, SAFETY_RE, CODE_RE)
#: A label: resolution numbers, then optionally the box and the suffixes.
LABEL_RE = re.compile(r"^(?P<nums>\d+(?:_\d+)?)(?:_Gam[\d.]+_[\d.]+(?P<suffix>(?:_[A-Za-z0-9]+)*))?$")
#: A parameter folder, ``ra1e8`` or ``pr3e-3``.
PARAM_RE = re.compile(r"^(ra|pr)\d+(\.\d+)?e[-+]?\d+$")


def is_variant(token: str) -> bool:
    """Whether a label suffix is a known variant (timestepper or safety).

    Parameters
    ----------
    token : str
        One ``_``-separated part of a label after the box (a timestepper, a safety divisor
        or the code version).

    Returns
    -------
    bool
    """
    return any(r.match(token) for r in VARIANT_RES)


def conforming(label: str) -> str | None:
    """Why a run label does not follow the naming convention, or None if it does.

    Parameters
    ----------
    label : str
        Last part of the run path.

    Returns
    -------
    str or None
        The reason, for the skipped lists of :mod:`rbc.collect` and :mod:`rbc.archive`.
    """
    m = LABEL_RE.match(label)
    if not m:
        return "label is not <N_z>[_<N_x>]_Gam<Lx>_<Ly>[_suffix]"
    if "_Gam" not in label and "_" not in m["nums"]:
        return "label has no _Gam part and no N_x"
    bad = [t for t in (m["suffix"] or "").split("_") if t and not is_variant(t)]
    if bad:
        return f"unknown label suffix {'_'.join(bad)!r} (add it to rbc.naming if it is a real variant)"
    return None
