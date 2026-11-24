# Directories and naming

## The repository

```text
rbc_scripts/
├── sim/rayleigh_benard.py     the Dedalus simulation
├── shell/                     job scripts and workflow functions (see the workflow page)
├── rbc/                       the Python package
│   ├── cases.py               naming conventions, slices, loading cases.csv and results.csv
│   ├── io.py                  reading file-handler output across restarts
│   ├── collect.py             all runs -> results.csv
│   ├── jobs.py                the per-job log jobs/jobs.csv
│   ├── housekeeping.py        after each job: load check, archive state, pruning
│   ├── archive.py             copying the keep list to project space
│   ├── naming.py              what counts as a run folder (labels and their suffixes)
│   ├── resources.py           job history and core-hours of a run
│   ├── restart.py             choosing, keeping and pruning checkpoints
│   ├── regrid.py              changing the resolution of a checkpoint
│   ├── shutdown.py            collective graceful stop
│   ├── memguard.py            stopping cleanly before a node runs out of memory
│   ├── vast.py                file-handler fixes for Trillium, fast restart loading
│   ├── bench.py, plan.py      choosing resolution and node count (benchmarking)
│   ├── style/                 Matplotlib style sheets, colours and markers
│   ├── analysis/              nusselt, profiles, resolution, variants, report, pipeline, exponents
│   ├── spectra/               core, cumulative, snapshots, compare
│   ├── plots/                 one module per paper figure, and all
│   └── vis/                   fields, slices, jointpdf, render3d
├── data/cases.csv             the registry of parameter points (in git)
├── testing/                   resolution-testing scripts, outside the package until validated
├── docs/                      these pages
├── requirements.txt           simulation environment
└── requirements_vis.txt       visualization environment
```

The old scripts and where their code went are listed in {ref}`old-to-new`.

## The run tree

Every simulation is one {term}`run directory` on scratch:

```text
$SCRATCH/ollie_rb_data/3d/ra1e8/pr1e0/108_Gam2_2
                      │   │     │     └── label: <N_z>[_<N_x>]_Gam2_2[_<stepper>][_safety<k>][_v2]
                      │   │     └──────── Pr = 1   (pr<mantissa>e<exponent>)
                      │   └────────────── Ra = 10^8
                      └────────────────── dimension
```

Ra and Pr are written as `1e<k>` on whole decades and `3e<k>` on half-decades, so
$Pr = 10^{-2.5} \approx 3.2\times10^{-3}$ is `pr3e-3`. {func}`rbc.cases.parse_run_path`
reads them back as exact half-decade exponents ($\log_{10}$ values), which is how every
script identifies a run; {func}`rbc.cases.folder_value` goes the other way.

The label starts with the number of Chebyshev modes $N_z$. `Gam2_2` is the
{term}`aspect ratio` Γ = (2,2). The baseline run has $N_x = N_y = 2N_z$, RK222 and the
default CFL safety factor; anything else is written into the label
({func}`rbc.cases.parse_label`):

| Label | Run |
|---|---|
| `192_Gam2_2` | $N_z = 192$, $N_x = N_y = 384$, RK222, default safety (the baseline) |
| `192_384_Gam2_2` | the same, with $N_x$ written out; any other $N_x$ is written this way, e.g. `192_512_Gam2_2` |
| `192_Gam2_2_rk443` | timestepper RK443 (any Dedalus scheme name, lower case: `rk111`, `sbdf2`, `cnab2`, ...) |
| `192_Gam2_2_safety2` | CFL safety factor divided by 2 (`safety4`: by 4; `safety1p5`: by 1.5) |
| `192_Gam2_2_rk443_safety2` | both |
| `48_Gam2_2_v2` | made with the Dedalus v2 scripts before 2025 ({ref}`v2-runs`) |

$N_x$ must be even (RealFourier) and should factor into small primes for the FFTs.

Older runs may have the form `<N_z>_<N_x>` without `Gam` (`162_384`); it is still read.
A folder in the tree whose name does not follow the convention (`192_old`,
`144_Gam2_2_old`, `temp_restart`, files at the Pr level) is not a run: {mod}`rbc.collect`
and {mod}`rbc.archive` leave it out and list it, with the reason, at the end of their
output; nothing is renamed, moved or deleted, and the post job still analyses and prunes it
like any run. Rename a folder to make it count. The rules, and the list of allowed
suffixes (timesteppers, `safety<k>` and `v2`), are in {mod}`rbc.naming`: a new kind of
variant suffix is added there.

The label is a name; `params.conf` is what the run used (`RES_Z`, `RES_HOR`, `STEPPER`,
`CFL_SAFETY`), so it wins where the two disagree, and the disagreement is reported
(`config_mismatch` in `results.csv`, a warning in `variants.txt`). The grid sizes used by
the analysis come from the output files themselves.

Runs in one parameter folder that differ in resolution, timestepper, safety factor or code
version are compared automatically ({mod}`rbc.analysis.variants`,
{ref}`resolution-error-budget`). Only baseline runs (no suffix) are candidates for the
{term}`production run`, unless a point has none: so a v2 run is used only where it is the
only data.

(v2-runs)=
### Runs from the Dedalus v2 scripts

Runs made before 2025 with `rayleigh_benard_script3D.py` (fixed timestep) or
`rayleigh_benard_script3D-2.py` (CFL timestep) carry the suffix `_v2`. They have only
`analysis/` (and `state/`, in the Dedalus v2 format), and their analysis tasks are running
time integrals rather than instantaneous values ({mod}`rbc.legacy`). The pipeline
recognizes them from the files (the task `h_avg_K` exists only there), so nothing has to be
set by hand:

- Nu comes from ⟨wT⟩ alone, the only identity they wrote, and the convergence rule is
  applied to it alone. The window mean is exact: the difference of the integral over the
  window, divided by its length.
- The profiles come from `analysis/`, which held them. Runs from the CFL script wrote no
  ⟨v²⟩, so their horizontal-velocity boundary-layer numbers are left out.
- With no `params.conf`, the window starts at the MSER-5 estimate.
- They are never continued: their checkpoints are in the v2 format. The archive leaves
  `state/` out, as for every run.
- An `info.txt` from the old `analysis.py` is kept; for other runs the reports remove it.

The integrity report checks that the label and the files agree (`analysis files: v2 format,
label says v2`), so a v2 run without the suffix shows up as CHECK.

## Inside a run directory

```text
108_Gam2_2/
├── params.conf               settings of this run
├── run_sim.sh                job script (run_sim_trillium.sh on Trillium)
├── post.sh, submit.sh        post-processing job and submission (copied by sim_ready.sh)
├── origin.txt                the cluster this run belongs to (written by its first job)
├── jobs/                     job_sim_<jobid>.out and job_post_<jobid>.out, one log per job,
│                             and jobs.csv, one row per simulation job
├── stop_reason.txt           why the last job stopped
├── PRUNE_HOLD                only after an unclean job: why pruning is off (delete once seen)
├── state/                    checkpoints: state_s<N>.h5 (+ state_s<N>/ process files)
├── archive/state.h5          one recent checkpoint as a single plain file (the one archived)
├── restart/restart.h5        link to (or regridded copy of) the checkpoint to restart from
├── analysis/                 volume averages, every A_FREQ time units
├── horizontal_analysis/      horizontally averaged profiles, every A_FREQ
├── spectra/                  spectra computed in the run, every SPEC_FREQ
├── snapshots/                full 3D fields (only with SNAPSHOTS=1)
├── outputs/                  everything the analysis writes (below)
├── visualization/            3D renders and movies
└── watchdog/                 stack dumps, only if a job hung
```

`outputs/` holds only what the analysis writes and can rebuild: the reports
`observables`, `integrity` and `resources` (`.txt` and `.pdf`), `nusselt.json`,
`profiles.json`, `profiles.npz`, `spectra.json`, `resolution.json`, `spec_range.txt` and
the spectra figures; each is described in {doc}`../reference/files`. Runs from before the
job log moved have `outputs/jobs.csv`; their next job moves it to `jobs/`.

Run directories made with the earlier scripts also contain `plotting.sh` and
`post_process.sh`, and their job logs at the top level; those scripts are no longer used.
`sim_ready.sh` is current again, as the helper that copies the scripts into a run
directory ({doc}`../getting-started/first-run`).

## Where copies live

Two copies, the same path below the top of each tree ({doc}`storage`):

| Copy | Top of the tree | Contents |
|---|---|---|
| working tree | Trillium `$SCRATCH/ollie_rb_data/3d` | everything; `results.csv` at the top |
| archive | Trillium project space: `~/links/projects/rrg-goluskin/ollie/ollie_rb_data/3d` | the keep list: analysis, horizontal_analysis, spectra, outputs, jobs, `archive/state.h5`, `params.conf`, `run_sim*.sh`, `stop_reason.txt`, `origin.txt` |

Runs made on Fir sit in the same layout on Fir's scratch until they are copied over.
