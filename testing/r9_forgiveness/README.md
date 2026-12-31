# R9: how forgiving Nu is to under-resolution (test only)

Tracker item R9. This is a diagnostic, kept out of the `rbc` package. It reads the run
tree and results.csv without changing them, and writes only into `out/` and `figures/`
in this folder. Both folders are in `.gitignore`, because they hold numbers from
results.csv, which stays private until publication. Never commit or push them (this
repository is public).

## Files

| File | What it does |
|---|---|
| `run_all.py` | Runs every step in order; the only command you need |
| `tails.py` | Exponential-tail fits (fitting-range rule, Fourier d, Chebyshev ln ρ, exact Bernstein ellipse) |
| `synthetic.py` | Tests the fits on functions with known singularities; `run_all` stops if they fail |
| `data.py` | The six studies (reference from `rbc.analysis.criteria.studies`), Nu of ⟨wT⟩ and ⟨\|∇T\|²⟩ with SEs from each `nusselt.json`, the η check, α, β, β − α, β + α at the nodes |
| `widths.py` | Task 2: tail fits of every study run and (by default) every production run, with automatic quality checks |
| `convergence_fit.py` | Task 1: N_1% from the runs that bracket 1% |
| `scales.py` | Task 3: which scale collapses the studies; ellipse test; all production points |
| `forgiveness.py` | Task 4: tests of H-B |
| `extrapolate.py` | Task 5: N_z needed at (6, −4); 256 against 288 |
| `common.py` | Output helpers, figure style, colours by expense |

The method and every definition are in each file's docstring.

Built against repository commit 025ca8d (28 Nov 2026). It uses these repository functions;
if one has been renamed since, the import error names it:
`rbc.cases` (`RESULTS_CSV`, `RUN_ROOT`, `CASES_CSV`, `folder_value`, `load_cases`,
`load_results`, `is_converged`), `rbc.analysis.criteria` (`studies`, `CLASSES`),
`rbc.analysis.exponents.prepare`, `rbc.spectra.core` (`spectra_files`, `load_spectra`,
`time_average`, `realfourier_forward`, `chebyshev_forward`, `chebyshev_grid`),
`rbc.spectra.cumulative.select_window`, `rbc.style` (`use`, `save`, `ranked_colours`,
`category_kw`).

## Running it on Trillium

**1. Put the folder in place (login node).** Unzip `r9_forgiveness.zip` into the
repository's `testing/` folder, so that
`$SCRATCH/rbc_scripts/testing/r9_forgiveness/run_all.py` exists. Nothing else in the
repository changes.

**2. Start an interactive job (`debugjob`).** The default run also fits the spectra of
every production run (about 50), which is too much I/O for a login node. Then:

```bash
export SCRIPTS_PATH=$SCRATCH/rbc_scripts ENV_PATH=$SCRATCH/ded3 C=1
source $SCRIPTS_PATH/shell/setup.sh && load_modules
cd $SCRIPTS_PATH
python3 -m testing.r9_forgiveness.run_all 2>&1 | tee testing/r9_forgiveness/run.log
```

Defaults: results.csv at `$SCRATCH/ollie_rb_data/3d/results.csv` (the Trillium copy), run
tree `$SCRATCH/ollie_rb_data/3d`, the repository's `data/cases.csv`, target (6, −4).
Change them with `--results`, `--root`, `--cases` or `--target`. `--no-production` skips
the all-points fits; that version is light enough for a login node.

If the debugjob runs out of time, submit the same lines as a batch job instead: copy the
`#SBATCH` header of `shell/analyse.sh` with `--time=01:00:00` and `--cpus-per-task=8`.
It runs on one core.

**3. What the folder needs.** Only the files already in the run tree:

| File | Status |
|---|---|
| `results.csv` (top of the tree) | Needed |
| `outputs/nusselt.json` of each run | Needed |
| `spectra/spectra_s*.h5` of each run | Needed (or snapshot-derived `snapshots/snapshots_s*_spectra.h5`) |
| `outputs/profiles.json` at (6, −4) | Used if present |
| State files, snapshots, `horizontal_analysis/`, `params.conf` | Not needed |

A run whose spectra cannot be read is listed with the reason and skipped; it does not
stop the job.

**4. Send back** the whole output, as one file:

```bash
cd $SCRIPTS_PATH/testing/r9_forgiveness && tar czf r9_out.tar.gz out figures run.log
```

## Outputs

`out/provenance.json` records the command, the commit, whether the working tree was
dirty, and the results.csv path, size, time and SHA-256. Every number in `out/` comes
from that one run.

Per step: `out/<step>.txt` is the readable summary, and `out/<step>.json` and
`out/<step>*.csv` are the full tables. Figures are in `figures/` (PDF and PNG):

- `synthetic` – test spectra with the fitted ranges;
- `widths_reference_spectra` – each study's reference spectra with the fitted ranges;
- `convergence` – |δ| against N_z per study, both formulas, with N_1%;
- `scales_collapse` – the measure q at N_1% per study, for each candidate;
- `scales_production_horizontal` – d against each length over all production runs;
- `forgiveness` – |δ| against (β − α) × vorticity gap, against D_HA, and |δ|/|β − α| against D_HA.

Every bootstrap and Monte Carlo draw uses seed 0, so a rerun on the same inputs gives
the same numbers.
