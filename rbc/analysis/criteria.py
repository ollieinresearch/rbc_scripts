"""Resolution criteria from the resolution studies, applied to every run.

A **study** is a (dim, Ra, Pr) with at least two converged baseline runs
(``converged_stat``; no timestepper, safety-factor or ``_v2`` suffix) at different
resolutions. Its reference is the finest converged run, and every coarser converged run
is compared with it on Nu from ⟨wT⟩::

    delta = Nu - Nu_ref,   sigma = sqrt(se² + se_ref²),   bound = |delta| + 2 sigma

in percent of Nu_ref - 1, classed by :func:`rbc.analysis.variants.status` (``good``:
bound <= tol, an equivalence test). The study's **verified run** is the coarsest run that,
with every converged run between it and the reference, is ``good``; the study's value of a
measure is that run's. With no verified run the reference's value is used, marked
unverified.

The **bar** of each measure (:data:`MEASURES`) is the largest value over all studies,
naming the study that sets it: a run at least as resolved as every verified run, in every
measure, passes. Each run gets ``crit_<measure>`` (its value over the bar), ``crit_margin``
(the smallest of those), ``crit_limit`` (which measure) and ``crit_pass``
(``crit_margin >= 1``; empty if the run has none of the measures).

Flags
    ``all agree``: every coarser converged run is ``good`` or ``likely good``, so the
    coarsest run tried still agrees and this study's values may be stricter than needed.
    ``none agree``: every coarser run is ``likely bad`` or ``bad``, so the reference itself
    is unverified and its values are only a lower bound on what is needed.

Exponent bias
    ``r_max`` is the largest bound (in % of Nu - 1) of the verified runs: a run that
    passes is assumed to be no worse. A secant over h decades with relative bias at most r
    at each end moves by at most 2r/(h ln 10): 0.87 r_max along a slice (h = 1) and
    1.74 r_max for a Pr secant (h = 1/2). Printed, not drawn.

Writes ``criteria.txt`` and ``criteria.json`` next to the results table. Run by
:mod:`rbc.collect`, which also adds the columns to ``results.csv``; alone it only reads
the table::

    python -m rbc.analysis.criteria [--results results.csv] [--tol 1]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from rbc import cases as rc
from rbc.analysis.variants import TOL_PCT, status

#: Measures tested: column -> label. Larger is better resolved for each.
MEASURES = {"n_delta_u_slope": "nodes in δ_u (slope)", "kmax_eta_h": "k_max η horizontal",
            "kmax_eta_z": "k_max η vertical"}
LN10 = np.log(10)


def _converged(r: pd.Series) -> bool:
    """Whether a results row passes ``converged_stat`` (else ``converged``; True if neither)."""
    for k in ("converged_stat", "converged"):
        v = r.get(k)
        if v is None or (isinstance(v, float) and np.isnan(v)):
            continue
        return str(v).strip().lower() not in ("false", "0", "0.0")
    return True


def measures(df: pd.DataFrame) -> pd.DataFrame:
    """The measures of :data:`MEASURES` for every row.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows.

    Returns
    -------
    pandas.DataFrame
        One column per measure (NaN where the row lacks it); ``kmax_eta_h`` is the smaller
        of ``kmax_eta_x`` and ``kmax_eta_y``.
    """
    col = lambda k: pd.to_numeric(df[k], errors="coerce") if k in df else pd.Series(np.nan, index=df.index)
    return pd.DataFrame({"n_delta_u_slope": col("n_delta_u_slope"),
                         "kmax_eta_h": np.fmin(col("kmax_eta_x"), col("kmax_eta_y")),
                         "kmax_eta_z": col("kmax_eta_z")}, index=df.index)


def studies(df: pd.DataFrame, tol: float = TOL_PCT) -> list[dict]:
    """Every resolution study in the results.

    Parameters
    ----------
    df : pandas.DataFrame
        All results rows (not just production).
    tol : float, optional
        Tolerance in percent of Nu - 1.

    Returns
    -------
    list of dict
        Per study: ``point`` (``"dim, log Ra, log Pr"``), ``ref``, ``runs`` (every baseline
        run, coarsest first, with ``label``, ``nz``, ``nx``, ``converged``, ``delta_pct``,
        ``sigma_pct``, ``bound_pct`` and ``status``), ``verified`` (label or None),
        ``basis`` (the run whose values are used), ``values`` (measure -> value),
        ``r_pct`` (bound of the verified run) and ``flag``.
    """
    m = measures(df)
    variant = df["variant"].fillna("").astype(str) if "variant" in df else pd.Series("", index=df.index)
    key = (df.get("stepper", pd.Series("", index=df.index)).map(str) + "|"
           + df.get("cfl_safety", pd.Series("", index=df.index)).map(str) + "|"
           + df.get("code", pd.Series("", index=df.index)).map(str))
    base = df[variant == ""]
    out = []
    for (dim, lra, lpr, _), g in base.groupby([base["dim"], base["log_ra"], base["log_pr"], key[base.index]]):
        g = g.assign(grid=g["nz"] * g["nx"].fillna(2 * g["nz"]) ** 2).sort_values(["grid", "label"])
        conv = g.apply(_converged, axis=1)
        c = g[conv]
        if c["grid"].nunique() < 2:
            continue
        ref = c.iloc[-1]
        q1 = ref["Nu"] - 1
        runs = []
        for i, r in g.iterrows():
            e = dict(label=r["label"], nz=int(r["nz"]), nx=None if pd.isna(r["nx"]) else int(r["nx"]),
                     converged=bool(conv[i]), delta_pct=np.nan, sigma_pct=np.nan, bound_pct=np.nan,
                     status="reference" if i == ref.name else ("unconverged" if not conv[i] else ""))
            if conv[i] and i != ref.name and r["grid"] < ref["grid"]:
                d = 100 * (r["Nu"] - ref["Nu"]) / q1
                s = 100 * float(np.hypot(r["Nu_se"], ref["Nu_se"])) / q1
                e.update(delta_pct=d, sigma_pct=s, bound_pct=abs(d) + 2 * s, status=status(d, s, tol))
            runs.append(e)
        coarser = [e for e in runs if e["status"] not in ("reference", "unconverged", "")]
        verified = None
        for e in reversed(coarser):
            if e["status"] != "good":
                break
            verified = e
        sts = {e["status"] for e in coarser}
        flag = ("all agree" if sts <= {"good", "likely good"} else
                "none agree" if sts <= {"likely bad", "bad"} else "")
        basis = g.loc[g["label"] == (verified or {"label": ref["label"]})["label"]].index[0]
        out.append(dict(point=f"{dim:g}, {lra:g}, {lpr:g}", dim=dim, log_ra=lra, log_pr=lpr, ref=ref["label"],
                        runs=runs, verified=verified and verified["label"], basis=g.loc[basis, "label"],
                        values={k: float(m.loc[basis, k]) for k in MEASURES},
                        r_pct=verified["bound_pct"] if verified else np.nan, flag=flag))
    return out


def bars(st: list[dict]) -> dict:
    """The bar of each measure: its largest value over the studies.

    Parameters
    ----------
    st : list of dict
        Output of :func:`studies`.

    Returns
    -------
    dict
        measure -> ``{"value": float, "set_by": point}`` (NaN and "" if no study has it).
    """
    out = {}
    for k in MEASURES:
        v = [(s["values"][k], s["point"]) for s in st if np.isfinite(s["values"][k])]
        out[k] = dict(zip(("value", "set_by"), max(v))) if v else dict(value=np.nan, set_by="")
    return out


def apply(df: pd.DataFrame, b: dict) -> pd.DataFrame:
    """Each row's measures against the bars.

    Parameters
    ----------
    df : pandas.DataFrame
        Results rows.
    b : dict
        Output of :func:`bars`.

    Returns
    -------
    pandas.DataFrame
        Copy with ``crit_<measure>`` (value / bar), ``crit_margin``, ``crit_limit`` and
        ``crit_pass`` (empty where no measure is known).
    """
    df = df.copy()
    m = measures(df)
    ratio = pd.DataFrame({f"crit_{k}": m[k] / b[k]["value"] for k in MEASURES}, index=df.index)
    for c in ratio:
        df[c] = ratio[c]
    known = ratio.notna().any(axis=1)
    df["crit_margin"] = ratio.min(axis=1)
    df["crit_limit"] = ""
    df.loc[known, "crit_limit"] = ratio[known].idxmin(axis=1).str.removeprefix("crit_")
    df["crit_pass"] = pd.Series(pd.NA, index=df.index, dtype="boolean")
    df.loc[known, "crit_pass"] = df.loc[known, "crit_margin"] >= 1
    return df


def exponent_bias(r_pct: float) -> dict:
    """Worst-case exponent bias from a relative bias of at most ``r_pct`` % at each point.

    Parameters
    ----------
    r_pct : float
        Relative bound, percent.

    Returns
    -------
    dict
        ``slice`` (secant over one decade, 2r/ln 10) and ``pr_secant`` (half a decade, 4r/ln 10).
    """
    r = r_pct / 100
    return dict(slice=2 * r / LN10, pr_secant=2 * r / (0.5 * LN10))


def _g(v, fmt=".3g") -> str:
    """A number for the text report, ``-`` if missing."""
    return format(v, fmt) if v is not None and np.isfinite(v) else "-"


def report(df: pd.DataFrame, st: list[dict], b: dict, tol: float) -> tuple[str, dict]:
    """Text and JSON summary of the criteria.

    Parameters
    ----------
    df : pandas.DataFrame
        Output of :func:`apply`.
    st, b
        Outputs of :func:`studies` and :func:`bars`.
    tol : float
        Tolerance used, percent of Nu - 1.

    Returns
    -------
    text : str
    rec : dict
        Contents of ``criteria.json``.
    """
    r = [s["r_pct"] for s in st if np.isfinite(s["r_pct"])]
    r_max = max(r) if r else np.nan
    eb = exponent_bias(r_max)
    L = [f"Resolution studies (Nu from <wT> against the finest converged run; good if |delta| + 2 sigma <= {tol:g}% "
         "of Nu-1):"]
    for s in st:
        L.append(f"  ({s['point']})  reference {s['ref']}" + (f"  FLAG: {s['flag']}" if s["flag"] else ""))
        for e in s["runs"]:
            L.append(f"    {e['label']:<26}{e['status']:<13}" + ("" if not np.isfinite(e["delta_pct"]) else
                     f"delta {e['delta_pct']:+8.3f}%  sigma {e['sigma_pct']:6.3f}%  bound {e['bound_pct']:6.3f}%"))
        L.append(f"    values from {s['basis']}" + ("" if s["verified"] else " (unverified: no coarser run is good)")
                 + ": " + ", ".join(f"{MEASURES[k]} {_g(v)}" for k, v in s["values"].items()))
    if not st:
        L.append("  none: no point has two converged baseline runs at different resolutions")
    L += ["", "Bars (largest value over the studies):"]
    for k, v in b.items():
        L.append(f"  {MEASURES[k]:<22}{_g(v['value']):>8}" + (f"  set by ({v['set_by']})" if v["set_by"] else
                                                                "  (no study has this measure)"))
    L += ["", f"r_max = {_g(r_max)}% of Nu-1 (largest bound of a verified run); worst-case exponent bias "
              f"{_g(eb['slice'], '.4f')} along a slice (one decade), {_g(eb['pr_secant'], '.4f')} for a Pr secant "
              "(half a decade)", ""]
    prod = df[df["production"].astype(bool)] if "production" in df else df
    L.append("Production runs (value / bar; studies met per measure; margin = smallest ratio):")
    for _, row in prod.sort_values(["dim", "log_ra", "log_pr"]).iterrows():
        parts = []
        for k in MEASURES:
            v = measures(row.to_frame().T)[k].iloc[0]
            met = sum(np.isfinite(s["values"][k]) and v >= s["values"][k] for s in st)
            n = sum(np.isfinite(s["values"][k]) for s in st)
            parts.append(f"{k} {_g(row[f'crit_{k}'], '.2f')} ({met}/{n})")
        verdict = "-" if pd.isna(row["crit_pass"]) else ("pass" if row["crit_pass"] else "FAIL")
        pt = f"({row['dim']:g}, {row['log_ra']:g}, {row['log_pr']:g})"
        L.append(f"  {pt:<16}{row['label']:<24}{verdict:<5}"
                 f"margin {_g(row['crit_margin'], '.2f')} ({row['crit_limit'] or '-'}); " + ", ".join(parts))
    clean = lambda v: None if isinstance(v, float) and not np.isfinite(v) else v
    rec = dict(tol_pct=tol, r_max_pct=clean(r_max), exponent_bias={k: clean(v) for k, v in eb.items()},
               bars={k: {kk: clean(vv) for kk, vv in v.items()} for k, v in b.items()},
               studies=[{k: ({kk: clean(vv) for kk, vv in v.items()} if isinstance(v, dict) else
                             [{kk: clean(vv) for kk, vv in e.items()} for e in v] if k == "runs" else clean(v))
                         for k, v in s.items()} for s in st])
    return "\n".join(L) + "\n", rec


def run(df: pd.DataFrame, out_dir: Path, tol: float = TOL_PCT) -> pd.DataFrame:
    """Find the studies, set the bars, apply them and write ``criteria.txt`` / ``.json``.

    Parameters
    ----------
    df : pandas.DataFrame
        All results rows.
    out_dir : pathlib.Path
        Folder for the two files.
    tol : float, optional
        Tolerance in percent of Nu - 1.

    Returns
    -------
    pandas.DataFrame
        ``df`` with the columns of :func:`apply`.
    """
    st = studies(df, tol)
    b = bars(st)
    df = apply(df, b)
    text, rec = report(df, st, b, tol)
    (out_dir / "criteria.txt").write_text(text)
    (out_dir / "criteria.json").write_text(json.dumps(rec, indent=1, default=lambda v: v.item()))
    flagged = [f"({s['point']}) {s['flag']}" for s in st if s["flag"]]
    print(f"criteria: {len(st)} studies" + (f"; flagged: {', '.join(flagged)}" if flagged else "")
          + f"; r_max = {_g(rec['r_max_pct'])}%; wrote {out_dir / 'criteria.txt'}")
    return df


def get_parser() -> argparse.ArgumentParser:
    """Command-line options (see the module docstring).

    Returns
    -------
    argparse.ArgumentParser
    """
    p = argparse.ArgumentParser(prog="python -m rbc.analysis.criteria", description=__doc__.split("\n")[0])
    p.add_argument("--results", type=Path, default=rc.RESULTS_CSV, help="results table (default: rbc.cases.RESULTS_CSV)")
    p.add_argument("--tol", type=float, default=TOL_PCT, help="agreement tolerance in percent of Nu-1")
    return p


def main(argv=None) -> None:
    """Command-line entry point: read the table, write ``criteria.txt`` next to it.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments (default: ``sys.argv[1:]``).
    """
    a = get_parser().parse_args(argv)
    df = pd.read_csv(a.results)
    run(df, a.results.parent, a.tol)
    print((a.results.parent / "criteria.txt").read_text())


if __name__ == "__main__":
    main()
