# `cases.csv` and `results.csv`

Two tables drive every figure. They join on `(dim, log_ra, log_pr)`.

## `cases.csv`: what should exist

`data/cases.csv` is edited by hand. One row per parameter point, whatever resolutions
were run there:

```text
dim, log_ra, log_pr, status,   res_check, nz, notes
3,   7,      -1.5,   finished, 1,         ,
3,   8,      -2.5,   running,  0,         , restarted from 6e-3 run
```

| Column | Meaning |
|---|---|
| `dim` | 3 (2 for the earlier two-dimensional runs) |
| `log_ra`, `log_pr` | $\log_{10} Ra$ and $\log_{10} Pr$, multiples of 0.5 |
| `status` | `finished`, `running` or `planned` |
| `res_check` | 1 if this point is a {term}`resolution study`: only these set the resolution criteria ({ref}`resolution-criteria`) |
| `nz` | optional: pins the {term}`production run` to this $N_z$ |
| `notes` | free text |

Lines starting with `#` are ignored, so a point can be switched off without deleting it.
{func}`rbc.cases.load_cases` checks for unknown statuses and duplicated points.

Nothing else needs editing when points are added: slices are found automatically as
every line through at least three points ({func}`rbc.cases.slices`), and the parameter
map ({mod}`rbc.plots.param_grid`) draws filled circles for finished points, open circles
for running ones and stars for resolution studies.

## `results.csv`: what was computed

Written by {mod}`rbc.collect` at the top of the run tree, one row per run directory. On
Trillium, as a job, since it may recompute many runs:

```bash
cd $SCRATCH/ollie_rb_data/3d && sbatch $SCRATCH/rbc_scripts/shell/analyse.sh                  # all runs
cd $SCRATCH/ollie_rb_data/3d && sbatch $SCRATCH/rbc_scripts/shell/analyse.sh --recalculate    # redo every run (e.g. after changing AVG_TIME)
```

`analyse.sh` runs `python -m rbc.collect ROOT` (the default ROOT is `$RBC_RUNS`, else
`$SCRATCH/ollie_rb_data/3d`), then {mod}`rbc.spectra.compare` in every parameter folder
with two or more runs with spectra. For each run, {mod}`rbc.analysis.pipeline` reuses
`outputs/*.json` if they are newer than the data and otherwise runs the analysis and
rewrites the {ref}`reports <reports>`. Runs are processed in parallel (`--jobs`). Every
parameter folder with two or more runs is then compared ({mod}`rbc.analysis.variants`).
The output is `ROOT/results.csv` (or `--out`); the figures read it from there
({data}`rbc.cases.RESULTS_CSV`).

**Nothing is left out silently.** The end of the log lists every folder in the tree that
was not analysed, with the reason: names that do not follow the naming convention
({doc}`directories`), folders without `analysis/` or whose `analysis/` holds no writes
(for example only an empty merged `analysis.h5`), paths matching `--exclude` (default
`_old` or `test`), and runs whose analysis raised an error. A single set without writes
(a job killed before its first write) is skipped with a warning naming it; the rest of the
run is analysed.

The table is also written as `results.parquet` when `pyarrow` is importable: the same data
with column types preserved, convenient for pandas (`pd.read_parquet`).

(results-running)=
### `results_running.csv`: every point as if finished

The figures use only points whose `cases.csv` status is `finished`. To see what they will
look like once every run is done, `rbc.collect` also writes `results_running.csv` (and
`.parquet`) next to `results.csv`: the same rows, with `status` set to `finished` for every
one, and the real status kept as `cases_status` (`finished`, `running`, `planned`, or
`not in cases.csv`). Give it to any figure:

```bash
python -m rbc.plots.all --results $SCRATCH/ollie_rb_data/3d/results_running.csv --png
```

Every point is then drawn and fitted with its production run's current values: for a
point still running, the finest run so far over the window it has so far. Those values
can still change, so these figures are previews, not results.

### Production runs

Where a point has several resolutions, one row is flagged `production`: the $N_z$ pinned in
`cases.csv`, else the finest converged run (`converged_stat`), else the finest run. Figures
use production rows unless they need all of them (the resolution study).

`cases.csv` is never written by a script. {mod}`rbc.collect` prints the points it found
results for but that have no row, as lines ready to paste (status `finished` if the
production run is converged, else `running`); until a point has a row it is in no figure.
To see every point at once:

```bash
python -m rbc.cases status --results $SCRATCH/ollie_rb_data/3d/results.csv
```

prints, per point, the `cases.csv` status, whether it is a study, the production run,
`converged_stat`, the thirds check, the criteria verdict, margin and smallest grid, and the
study's flags.

### One tree

All runs are analysed in one place, Trillium's working tree ({doc}`storage`), so there is
no merging of tables from different clusters. Each row's `origin` is the cluster the run
belongs to (its `origin.txt`, else the cluster of its last job).

(simple-results)=
### A simple `Ra,Pr,Nusselt` file

Every Nu figure can also be made from a three-column file, bypassing the run tree and
`rbc.collect`:

```text
Ra,Pr,Nusselt
1e5,1,4.47
1e5,0.003,3.20
1e6,0.003,6.10
```

Pass it wherever a figure takes `--results`; the format is detected automatically
({func}`rbc.cases.read_simple_results`):

```bash
python -m rbc.plots.all --results nusselt.csv --png
python -m rbc.plots.scaling --q Nu --norm law --results nusselt.csv
```

- The columns are Ra, Pr and Nu in that order; the header line is optional.
- Values are the numbers themselves. If every Ra is below 100, all values are read as
  log10 instead (convection needs Ra > 1708, so this cannot be confused).
- Ra and Pr within 0.05 decades of a half-decade are snapped to it, so `0.003` and
  `0.00316` both mean $10^{-2.5}$; points off the grid are kept and listed.
- Every point counts as a finished production run, `cases.csv` is not used (the parameter
  map is drawn from the file's points), and there are no standard errors, so fits are
  unweighted.
- A point given twice is an error, listing the duplicates.

`rbc.plots.all` then makes the parameter map, the compensated Nu and $Nu - 1$ plots, the
fixed-parameter plot, the exponents and the contours, and skips the Re, boundary-layer and
resolution figures, which need columns this file does not have.

(results-columns)=
### Columns

| Column | Meaning |
|---|---|
| `origin`, `path` | the cluster the run belongs to (`origin.txt`, else its last job's), and the run directory |
| `dim`, `log_ra`, `log_pr`, `label` | from the path |
| `nx`, `ny`, `nz` | grid (modes), from the files |
| `stepper`, `cfl_safety`, `variant` | timestepper, CFL safety factor (from `params.conf`) and the label suffix (empty for a baseline run) |
| `code` | `v2` for a run made with the Dedalus v2 scripts ({ref}`v2-runs`), else `v3` |
| `config_mismatch` | where the label and `params.conf` disagree |
| `t0`, `t1`, `T_avg`, `n_samples` | averaging window and its length |
| `Nu`, `Nu_se` | Nu from $\langle wT\rangle$ and its batch-means standard error |
| `Nu_gradT`, `Nu_vort` | Nu from $\langle\lvert\nabla T\rvert^2\rangle$ and from $\langle\lvert\omega\rvert^2\rangle$ (empty for v2 runs) |
| `Nu_plates`, `plate_imbalance_z` | mean of the two plate fluxes; their difference in standard errors (only when the plate-flux computation is on; it is currently off) |
| `section_spread_pct`, `qoi_spread_pct` | largest spread of $Nu-1$ over thirds of the window, and between $\langle wT\rangle$ and $\langle\lvert\nabla T\rvert^2\rangle$ (%) |
| `vort_diff_pct` | $Nu-1$ from the vorticity identity minus that from $\langle wT\rangle$, in % (resolution diagnostic, not a convergence check) |
| `converged` | sections within 1% for $\langle wT\rangle$ and $\langle\lvert\nabla T\rvert^2\rangle$ (the original rule; reported, flagged when it disagrees) |
| `Nu_se_tau`, `tau_int`, `n_eff` | standard error from the autocorrelation time (for comparison only, {ref}`why-batch-means`), the time itself, effective samples |
| `p_sections`, `drift_z` | section test and trend over the window (worse of the two checked identities) |
| `t0_mser` | MSER-5 estimate of the end of the transient |
| `converged_stat` | the statistical rule, which decides whether the run counts as converged ({doc}`../theory/convergence`) |
| `Re`, `Re_se`, `Re_rms` | Reynolds number from the volume average and from the profiles |
| `delta_T`, `delta_T_rms`, `delta_u`, `delta_u_slope` | boundary-layer thicknesses ({doc}`../theory/boundary-layers`) |
| `n_delta_*` | Chebyshev nodes inside each layer (vertical only) |
| `uh_peak`, `u_wall_slope` | peak of the horizontal rms velocity and its wall gradient, from which $Re_s$ and $Re_\tau$ follow ({ref}`reports`) |
| `Nu_flux_spread_pct` | spread of the total heat flux over $z$ (%) |
| `D_<field>_<panel>` | spectral decades of the time-mean spectrum; field `vel` or `temp`, panel `nz`, `h`, `perp`, `3d`, `meanz` ({doc}`../theory/resolution`) |
| `Dmin_<field>_<panel>` | smallest decades of any single write |
| `D_<field>_<dir>`, `Dse_*`, `Dk2_*`, `pileup_*` | per direction `x`, `y`, `z`, `meanz`: decades, bootstrap standard error, derivative-weighted decades, pile-up ({mod}`rbc.analysis.resolution`) |
| `D_run`, `D_run_at`, `D_run_se`, `screen` | smallest of the x, y, z decades, where, its standard error; screening verdict (`pass`, `within 2 SE`, `below`, `pile-up`) |
| `eta`, `eta_T`, `kmax_eta_<dir>`, `kmax_etaT_<dir>` | Kolmogorov and thermal scales, and $\pi\eta/\Delta$ per direction, from Nu and the grid (every run, spectra or not) |
| `Lx`, `Ly` | box size: `LX`, `LY` in `params.conf`, else from the label (`Gam2_2`) |
| `crit_<measure>`, `crit_margin`, `crit_limit`, `crit_pass` | each resolution measure over its bar, the smallest ratio, which measure, and whether it is at least 1 ({ref}`resolution-criteria`) |
| `crit_nz_min`, `crit_nz_by`, `crit_nx_min` | smallest grid meeting every bar at this run's Nu and $\delta_u$, and the measure that sets $N_z$ |
| `dx`, `dy`, `dz`, `dz_wall` | largest grid spacings; first Chebyshev node from the wall |
| `B_res`, `B_dt`, `B_sys`, `B_res_vs`, `B_dt_vs` | systematic bounds on Nu from resolution and timestep pairs, and the run each came from ({mod}`rbc.analysis.variants`) |
| `B_code`, `B_code_vs` | difference bound between a v2 run and the v3 run on the same grid, and the other run; reported, not part of `B_sys` |
| `Nu_sys` | systematic bound drawn by `--errorbars all`: `B_sys` where measured, empty elsewhere ({ref}`resolution-error-budget`) |
| `crit_<measure>`, `crit_margin`, `crit_limit`, `crit_pass` | each resolution measure (`n_delta_u_slope`, `kmax_eta_h`, `kmax_eta_z`) over its bar from the studies, the smallest ratio, which measure, and whether it is at least 1 ({ref}`resolution-criteria`) |
| `n_jobs`, `t_run`, `iterations`, `dt_mean` | job history: jobs, time simulated, steps, mean timestep |
| `wall_hours`, `ranks`, `core_hours`, `core_hours_source` | cost; the source says whether it is logged or estimated |
| `production` | the row used for this point's results |
