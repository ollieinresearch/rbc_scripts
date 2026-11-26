# Output files

Everything a run writes, in its {term}`run directory`. HDF5 files from Dedalus share one
layout: `scales/` holds per-write metadata (`sim_time`, `iteration`, `timestep`,
`wall_time`, `write_number`) and grids, and `tasks/` holds one dataset per output, with
time as the first axis. Read them with {func}`rbc.io.load_series`, which joins sets across
restarts correctly.

## Written by the simulation

`analysis/analysis_s<N>.h5`, every `A_FREQ` (volume averages, scalars):

| Task | Quantity |
|---|---|
| `avg_wT` | $\langle wT\rangle$ |
| `avg_grad_T_sq` | $\langle\lvert\nabla T\rvert^2\rangle$ |
| `avg_vorticity_sq` | $\langle\lvert\boldsymbol\omega\rvert^2\rangle$ |
| `avg_K` | $\langle\lvert\boldsymbol u\rvert^2\rangle$ (twice the kinetic energy) |
| `Ra`, `Pr` | the parameters, for files without a parseable path |

`horizontal_analysis/horizontal_analysis_s<N>.h5`, every `A_FREQ` (horizontal averages,
profiles in $z$ on the dealiased Chebyshev grid, attached as a dimension scale):

| Task | Quantity |
|---|---|
| `avg_T` | $\langle T\rangle_h$ |
| `avg_u_sq`, `avg_v_sq`, `avg_w_sq` | $\langle u^2\rangle_h$, $\langle v^2\rangle_h$, $\langle w^2\rangle_h$ |
| `avg_T_sq` | $\langle T^2\rangle_h$ |
| `havg_wT` | $\langle wT\rangle_h$ |

Runs made with the Dedalus v2 scripts ({ref}`v2-runs`) have only
`analysis/<prefix>analysis_s<N>.h5` (sometimes with a merged `analysis.h5`, which is
ignored when set files exist), written every 100 iterations. `avg_wT` and `avg_K` there are
running time integrals $\int_0^t\langle w T_\text{tot}\rangle\,dt'$ and
$\int_0^t\langle\lvert\boldsymbol u\rvert^2\rangle\,dt'$; `avg_T`, `avg_T_sq`, `avg_u_sq`,
`avg_v_sq` (fixed-timestep script only) and `avg_w_sq` are running time integrals of
horizontal-average profiles at scale 1 with $z \in [-1/2, 1/2]$, of the deviation
$T = T_\text{tot} - (1/2 - z)$ from the conduction profile; `h_avg_K` is their kinetic-energy
sum. The other tasks are point values at the origin. See {mod}`rbc.legacy`.

`state/state_s<N>.h5` (+ folder of process files in `virtual` mode): the full solution,
in coefficient space by default; one write per set.

`snapshots/snapshots_s<N>.h5`, every `SNAPS_FREQ` with `SNAPSHOTS=1`, 30 writes per set:
`temperature`, `u` (3 components), `vorticity` ($\lvert\boldsymbol\omega\rvert^2$), on the
dealiased grid.

`spectra/spectra_s<N>.h5`, every `SPEC_FREQ`: groups `vel/` and `temp/` with datasets
`E_kx`, `E_ky`, `E_nz`, `E_perp`, `E_3d`, `mean_E_nz` (time × mode); `modes/` with the
mode-number axes and shell counts; attributes with the grid and box. See
{mod}`rbc.spectra.core`.

`jobs/jobs.csv` ({mod}`rbc.jobs`): one row per simulation job, appended when it ends.
It cannot be regenerated, so it is with the job logs rather than in `outputs/`. Runs from
before have `outputs/jobs.csv` with the first 19 columns; the next job moves it here and
leaves the new columns blank for old rows.

| Column | Meaning |
|---|---|
| `finished` | date and time the job ended |
| `job_id`, `cluster`, `nodes` | from Slurm |
| `ranks`, `cpus_per_rank`, `mesh` | parallel layout |
| `nx`, `ny`, `nz` | grid (modes) |
| `t_start`, `t_end`, `iter_start`, `iter_end` | stretch of simulation covered |
| `wall_s`, `setup_s`, `loop_s` | wall-clock seconds: total, before the loop, in the loop |
| `core_hours` | `wall_s × ranks × cpus_per_rank / 3600` |
| `stop_reason` | `finished`, `deadline`, `SIGUSR1`, `memory`, `nonfinite`, ... |
| `stepper` | the Dedalus timestepper |
| `dedalus` | Dedalus version |
| `rbc_commit` | commit of rbc_scripts, with `+dirty` if tracked files had uncommitted changes |
| `ic_file`, `ic_write` | the checkpoint the job started from (resolved through the `restart/restart.h5` link; for a regridded or archived file, also the set it was made from) and its write number; `fresh` for a random start |
| `pruned` | filled in by the post job: `yes: kept …; deleted n`, or `no: <reason>` ({mod}`rbc.housekeeping`) |

`stop_reason.txt`: the last job's stop reason. `origin.txt`: the cluster the run belongs
to, written by its first job. `watchdog/`: stack dumps, kept only if a job hung.

## Written by the post-processing job

`archive/state.h5` ({mod}`rbc.housekeeping`): one recent checkpoint as a single plain file
(one write, the same layout as a state set, no process files), with the attribute
`archived_from` naming the set and write. Rewritten when more than 7 days old.

`PRUNE_HOLD`: one line per job after which pruning was held (job, reason, Slurm state and
stop reason). Present only after an unclean job or a failed load check; delete it once
you have looked.

## Written by the analysis

`outputs/observables.txt`, `observables.pdf`, `integrity.txt`, `integrity.pdf`,
`resources.txt`, `resources.pdf`: the reports ({ref}`reports`), from
{mod}`rbc.analysis.report`.

`outputs/nusselt.json`, from {func}`rbc.analysis.nusselt.compute`:
`Ra`, `Pr`, the window (`t_start`, `t_end`, `t0`, `t1`, `T_avg`, `n_samples`), `t0_mser`,
`criteria`, `convergence_qoi` (the identities checked: ⟨wT⟩ alone for a v2 run), `format`
(`v2` or `v3`); per identity (`avg_wT`, `avg_grad_T_sq` unless a v2 run, and
`avg_vorticity_sq` if it was written) and for `Re`:
the value, `sections`, `spread_pct`, `se` (overlapping batch means), `se_nbm` (ordinary
batch means), `n_blocks`, `block_len`,
`block_r1`, `se_rel_uncertainty`, `se_tau`, `tau_int`, `n_eff`, `rel_se`, `p_sections`,
`drift_pct`, `drift_z`; `Nu`, `Nu_se`, `qoi_spread_pct` (NaN for a v2 run), `vort_diff_pct`, `converged`,
`converged_stat`, `t0_request` (the window start asked for: a time or `auto`); and `plates` (`Nu_bot`, `Nu_top`, `imbalance_pct`, `imbalance_z`) when the
plate-flux computation is on (currently off).

`outputs/profiles.npz`, from {func}`rbc.analysis.profiles.compute`: arrays `z` (centred,
$-1/2 \dots 1/2$), `T`, `w_rms`, `uh_rms`, `u2`, `theta_rms`, `nu_z`.

`outputs/profiles.json`: `Ra`, `Pr`, `nz`, the window, `Nu_wall_bot`, `Nu_wall_top`,
`Re_rms`, the boundary-layer thicknesses and node counts (empty where a thickness is not
defined), `z_file` (the grid's range in the file), `z_span` and `z_span_expected` (its
span after centring, and that of Gauss points on the unit height), `T_form` and
`T_sq_form` (how the file stored temperature and its square: `total`, `total, offset …
removed`, `total, centred`, `perturbation` or `unknown (walls …)`), `Nu_flux_mean`,
`Nu_flux_spread_pct`.

`outputs/spectra.json`, from {func}`rbc.spectra.cumulative.write_json`: the window, the
grid, and `D_`, `Dmin_`, `pileup_` for each field and panel, and `D_<field>_meanz`.

`outputs/spec_range.txt`: the same decades as a table, with the time statistics of $D(t)$.

`outputs/resolution.json`, from {func}`rbc.analysis.resolution.compute` (its text and
figures are in the integrity report; `resolution.txt` and `resolution.pdf` only when the
module is run alone): the per-direction decades and their errors, the
scale tests, grid spacings, node counts and the run's configuration.

`<Ra>/<Pr>/outputs/variants.json` (and `variants.txt`, `variants.pdf`), from
{func}`rbc.analysis.variants.run`: per run `converged`, `B_res`, `B_dt`, `B_code` (v2
against v3 on the same grid; not part of `B_sys`), `B_sys` and where each came from; every
pair compared, with its `status`; `unused`, the runs left out and why.

`criteria.json` and `criteria.txt` next to `results.csv`, from
{func}`rbc.analysis.criteria.run`: when they were written, the tolerance, every study with
its runs (safety factor, class, bound and action), verified run, dividing line, values and flags, the designated points that
are not usable and why, the bar of each measure per dimension and the study that sets it,
`r_max_pct` and the worst-case exponent biases; the text adds the margin and smallest grid
of every production run.

`outputs/criteria.txt` in each run, from {func}`rbc.analysis.criteria.run_text`: that run
against the bars ({ref}`resolution-criteria`). Written by `rbc.collect` and by the post job.

Other figures: `cumulative_spectra_velocity.pdf`, `cumulative_spectra_temperature.pdf`,
`decades_timeseries.pdf`; in the parameter folder, `outputs/spectra_compare.pdf`; renders
and movies in `visualization/` (from `vis.sh`).

## Tables

`data/cases.csv` in the repository, and `results.csv` and `results_running.csv` (the same
rows, every point counted as finished; {ref}`results-running`) at the top of the run tree:
{doc}`../user-guide/cases-and-results`.
