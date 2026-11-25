# The workflow scripts

Everything a job does is a shell function in `shell/workflow.sh`, called by short job
scripts. This page follows a run through them; {doc}`parameters` lists the variables they
read.

## The files

| File | Role |
|---|---|
| `shell/sim_ready.sh` | Run in a new run directory: copies the job script for this cluster, `post.sh`, `submit.sh` and (if absent) `params.conf` into it. |
| `shell/bench_ready.sh` | Run in a new benchmark folder: copies `params.conf` and `bench.conf` (each only if absent) for {mod}`rbc.bench` ({doc}`../benchmarking`). |
| `shell/submit.sh` | Run on a login node in the run directory. Makes `jobs/` for the logs, submits the job script for this cluster and queues the run's `post.sh` after it, named `post_<simulation job ID>`. Warns, without stopping, about `PRUNE_HOLD`, an `origin.txt` naming another cluster, and a `post.sh` older than the housekeeping step. |
| `shell/run_sim.sh` | Job script for Fir, Rorqual and Nibi ({term}`Lustre`): launches with `srun`. |
| `shell/run_sim_trillium.sh` | Job script for Trillium ({term}`VAST`): launches with `mpirun`, ranks placed per {term}`L3 cache`. |
| `shell/post.sh` | One-node post-processing job: checkpoint housekeeping and this run's analysis. |
| `shell/analyse.sh` | One-node job you submit by hand: analysis of the whole tree, comparisons per (Ra, Pr), `results.csv` ({doc}`cases-and-results`). |
| `shell/vis.sh` | One-node job you submit by hand: snapshot movies ({doc}`visualization`). |
| `shell/archive.sh` | Run by hand on a data-mover node: copies the keep list to the archive ({doc}`storage`). |
| `shell/workflow.sh` | The functions below. |
| `shell/setup.sh` | Module lists and the `load_modules*` functions. |
| `shell/params.conf` | Template of the per-run settings; copied into each run directory. |
| `shell/install_envs.sh` | Creates the two Python environments ({doc}`../getting-started/install`). |
| `sim/rayleigh_benard.py` | The Dedalus simulation ({doc}`../theory/equations`). |

Every job script starts the same way: `source params.conf`, then `setup.sh` and
`workflow.sh` from the paths it sets.

## A simulation job

`run_sim.sh` (or `run_sim_trillium.sh`) calls, in order:

`print_params`
: Writes the date, job, cluster, every setting and a disk-quota summary
  (`disk_report`, using the Alliance `diskusage_report` command) to the log.

`record_origin`
: Writes `origin.txt` (the cluster the run belongs to) on the run's first job; on a job
  from another cluster it prints a warning ({ref}`fir-transfer`).

`load_modules`
: Loads `MODULES_SIM`, the VAST preload on Trillium, and activates the simulation
  environment. Sets `OMP_NUM_THREADS` to `C`.

`determine_ic`
: Decides between a fresh start and a restart ({doc}`restarts`): with `IC=1` it restarts
  if this run, or the run named by `RESTART_FROM`, has a checkpoint (a state set, or
  `archive/state.h5`). It runs {mod}`rbc.restart`, which takes this run's own newest
  readable checkpoint (or the one nearest `START_TIME`), or the other run's if this one
  has none yet, links it as `restart/restart.h5` (or regrids it there), and prints its
  index and time; the run then goes to that time plus `SIM_TIME`.

`set_deadline`
: Asks Slurm when the job ends and exports `RBC_DEADLINE`, `STOP_MARGIN` seconds earlier
  (at most a tenth of the time left), for the {ref}`graceful stop <graceful-stop>`.

`srun_sim` or `trill_run_sim`
: Builds the command line from `params.conf` (`rb_args`) and launches the simulation.
  The two launchers are compared in {doc}`clusters`.

`submit_post`
: Queues the run's `post.sh` (the repository's if the run has none), named
  `post_<this job's ID>`, if `submit.sh` did not already (it leaves a `.post_queued`
  marker). Trillium refuses `sbatch` from compute nodes, so there it only prints the
  command.

The simulation writes `stop_reason.txt` (`finished`, `deadline`, `SIGUSR1`, `memory`,
`nonfinite`, ...) and a row of `jobs/jobs.csv` ({mod}`rbc.jobs`) when it ends.

## A post-processing job

`post.sh` runs on one full node after the simulation job, whatever its exit state, and
calls `post_job`. Its steps live in `workflow.sh`, so a run's copy of `post.sh` needs
replacing only when its `#SBATCH` lines change.

`post_job`
: {mod}`rbc.housekeeping` (was the job's exit clean, does the newest checkpoint load, the
  weekly `archive/state.h5`, pruning to the 2 newest checkpoints, or `PRUNE_HOLD`;
  {doc}`storage`), then `post_process`. It finds the simulation job from its own name,
  `post_<ID>`.

`post_process`
: {mod}`rbc.analysis.pipeline`: Nu, Re and convergence ({mod}`rbc.analysis.nusselt`), then
  profiles, spectra and resolution from the averaging start it chose, then the
  observables, integrity and resources reports ({doc}`post-processing`).

A post job looks only at its own run: no snapshot plots, no copies to project space, no
comparison with other runs. Those are `vis.sh`, `archive.sh` and `analyse.sh`, which you
start when you want them.

## Other functions

`verify_load`, `trill_verify_load`
: Loads the newest checkpoint with both the fast loader and Dedalus' own, and reports the
  largest difference (should be 0). Run once at small scale after changing
  {mod}`rbc.vast`. The Trillium version launches with `mpirun`, which the VAST preload
  needs.

`plot_snapshots`
: A 3D render movie with {mod}`rbc.vis.render3d` (`vis.sh render`). Needs `SNAPSHOTS=1`
  and the visualization environment.

`plot_slices`
: A movie of horizontal slices of this run (temperature and vertical velocity at mid-height
  and in the thermal boundary layer) into `visualization/`, with {mod}`rbc.vis.slices`
  (`vis.sh slices`). Needs `SNAPSHOTS=1` and the visualization environment
  (`load_modules_plotting`).

`plot_compare_slices RUN_A RUN_B RUN_C ...`
: The same for any number of runs side by side, one row each; without arguments, the
  $Ra = 10^6$ runs at $Pr = 1$ and $Pr = 10^{-3.5}$ (`vis.sh compare RUN_A RUN_B ...`).

`test_parallel`, `reset_test`
: Run the simulation for `TEST_SECONDS` with each file-handler mode and HDF5 locking
  setting, deleting the test output between cases. For diagnosing filesystem problems.

`snapshot_spectra`
: Spectra of runs made before spectra were computed in the simulation
  ({mod}`rbc.spectra.snapshots`).

## Running pieces by hand

Every Python step is an ordinary command, so any of them can be rerun on a login node
or in an interactive job, for example after changing the averaging window:

```bash
source $SCRATCH/ded3/bin/activate
cd $RUN
python -m rbc.analysis.pipeline . --t0 120 --recalculate
```

(and set `AVG_TIME=120` in `params.conf` so the next post job keeps that window).

The full list is in {doc}`../reference/cli`.
