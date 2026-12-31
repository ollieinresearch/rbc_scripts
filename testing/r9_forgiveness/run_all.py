"""Run the whole R9 test in order. Read-only on the run tree; writes only into ``--out``.

Usage (from the repository root)::

    python -m testing.r9_forgiveness.run_all [--results PATH] [--root PATH] [--cases PATH]
        [--out DIR] [--no-production] [--no-plot] [--target 6,-4]

Steps: synthetic tests (stop if they fail) -> inputs, η check and exponents -> tail fits
(study runs, then every production run unless ``--no-production``) -> task 1 -> task 3 ->
task 4 -> task 5. ``out/provenance.json`` records the command, the repository commit, the
results.csv used (path, size, modification time, SHA-256) and the package versions, so every
number in ``out/`` traces to one run of this command.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import platform
import socket
import subprocess
import sys
import time
from pathlib import Path

from rbc import cases as rc
from . import common, convergence_fit, data, extrapolate, forgiveness, scales, synthetic, widths


def provenance(args, results: Path) -> dict:
    """Command, commit, input file identity and versions.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed arguments.
    results : pathlib.Path
        results.csv used.

    Returns
    -------
    dict
    """
    import numpy, pandas, scipy
    repo = Path(__file__).resolve().parents[2]
    git = lambda *a: subprocess.run(["git", "-C", str(repo), *a], capture_output=True, text=True).stdout.strip()
    st = results.stat()
    return dict(command=" ".join(sys.argv), time=datetime.datetime.now().isoformat(timespec="seconds"),
                host=socket.gethostname(), commit=git("rev-parse", "HEAD"), dirty=bool(git("status", "--porcelain")),
                results=str(results), results_bytes=st.st_size,
                results_mtime=datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds"),
                results_sha256=hashlib.sha256(results.read_bytes()).hexdigest(), root=str(args.root),
                cases=str(args.cases), seed=common.SEED, python=platform.python_version(), numpy=numpy.__version__,
                scipy=scipy.__version__, pandas=pandas.__version__)


def main(argv=None) -> int:
    """Parse arguments and run every step.

    Parameters
    ----------
    argv : list of str, optional
        Arguments (default: sys.argv).

    Returns
    -------
    int
        Exit status (1 if the synthetic tests fail).
    """
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", type=Path, default=rc.RESULTS_CSV, help="results.csv (default: top of the run tree)")
    p.add_argument("--root", type=Path, default=rc.RUN_ROOT, help="run tree (default: $SCRATCH/ollie_rb_data/3d)")
    p.add_argument("--cases", type=Path, default=rc.CASES_CSV, help="cases.csv (default: the repository's)")
    p.add_argument("--out", type=Path, default=common.HERE / "out", help="output folder for tables and text; "
                   "figures go next to it in figures/")
    p.add_argument("--no-production", action="store_true", help="skip the tail fits of every production run")
    p.add_argument("--no-plot", action="store_true", help="no figures")
    p.add_argument("--target", default="6,-4", help="target point log Ra,log Pr (default 6,-4)")
    a = p.parse_args(argv)
    common.set_out(a.out)
    plot = not a.no_plot
    t0 = time.time()
    common.write_json("provenance", provenance(a, a.results))

    print("== synthetic tests", flush=True)
    syn = synthetic.run(plot)
    if not syn["passed"]:
        print("Synthetic tests failed: stopping before any real data is fitted.")
        return 1
    print("== inputs", flush=True)
    ctx = data.run(a.results, a.cases, a.root)
    print("== tail fits", flush=True)
    wres = widths.run(ctx["runs"], None if a.no_production else ctx["prod"], a.root, plot)
    print("== task 1", flush=True)
    conv = convergence_fit.run(ctx["studies"], ctx["runs"], plot)
    print("== task 3", flush=True)
    sres = scales.run(ctx["studies"], ctx["runs"], conv, wres, None if a.no_production else ctx["prod"], plot)
    print("== task 4", flush=True)
    forgiveness.run(ctx["studies"], ctx["runs"], ctx["exps"], wres, plot)
    print("== task 5", flush=True)
    x, y = (float(v) for v in a.target.split(","))
    extrapolate.run(ctx, wres, sres, a.root, x, y, plot)
    print(f"Done in {time.time() - t0:.0f} s. Send back: {common.OUT} and {common.FIG}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
