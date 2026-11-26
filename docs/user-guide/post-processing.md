# Post-processing a run

After every simulation job, `post.sh` checks and prunes the run's checkpoints
({doc}`storage`) and then runs every analysis step below for that run, ending with three
reports. Nothing in it plots snapshots or looks at other runs. To redo it by hand (with the
simulation environment active):

```bash
python -m rbc.analysis.pipeline RUN --t0 auto --recalculate
```

Without `--recalculate`, steps whose output is newer than their data are skipped; that is
what {mod}`rbc.collect` does for every run of the tree. A changed AVG_TIME also counts:
`nusselt.json` records the window request it was computed for (`t0_request`), and a
different request, or a file written before requests were recorded, redoes the Nusselt
step and everything after it. Other changes (new analysis code) still need
`--recalculate`. Each step can also be run alone, as below.

Last, the run is compared with the resolution criteria of the last `collect`
(`outputs/criteria.txt`, its verdict as the last line of `integrity.txt`;
{ref}`resolution-criteria`).

(reports)=
## The three reports

Each is a `.txt` to read and a `.pdf` of figures, in `outputs/`
({mod}`rbc.analysis.report`, which can also rewrite them from the JSONs:
`python -m rbc.analysis.report RUN`).

`observables.txt`, `observables.pdf`: **the numbers**
: Nu from the three identities with overlapping batch-means standard errors (the vorticity one is
  reported only: it is a resolution diagnostic), Re and Pe = Re Pr, and the boundary
  layers: $\delta_T$, $\delta_u$ (peak and slope definitions), the peak velocity
  $U_\text{peak}$ and wall shear rate $S_w$, $Re_s = U_\text{peak}^2 (Ra/Pr)^{1/2} / S_w$
  and $Re_\tau = \tfrac12 S_w^{1/2} (Ra/Pr)^{1/4}$ (with $h = H/2$), and $Re_\tau Pr$
  ({doc}`../theory/boundary-layers`). The last line repeats the integrity verdict. The PDF
  has, for each Nu and for Re, the instantaneous value (whole run in grey, the window in
  colour, the thirds' means; the y range is the window's, so a transient before it can run
  off the panel) and the running mean with the standard-error band.

`integrity.txt`, `integrity.pdf`: **whether to trust them**
: The first line is the verdict: `OK`, or `CHECK:` followed by the rules that failed.
  The verdict uses the convergence rule on ⟨wT⟩ and ⟨|∇T|²⟩ (thirds within 1%, overlapping
  batch-means standard error, effective samples, section consistency, trend; {doc}`../theory/convergence`),
  whether the window starts after the MSER-5 end of the transient, and the run's health:
  rollbacks (a set starting before an earlier one, which replaces data) and gaps in
  `analysis/`, jobs moving between clusters more than once or the last one not on the
  cluster in `origin.txt`, a change of grid or
  timestepper between jobs, a `nonfinite` stop, `PRUNE_HOLD`, and the label disagreeing
  with `params.conf`. Below it: the details per identity (including the correlation
  between neighbouring block means, which should be near 0), the resolution screening
  ({doc}`../theory/resolution`; reported, not part of the verdict until `testing/`
  calibrates a threshold), the boundary-layer node counts and the flux $Nu(z)$, and each
  health check, including that the profile grid spans the unit height (files store z on
  [0, 1] or, in early v3 runs, [−½, ½]; it is centred on its own midpoint either way), the
  form the file stored temperature in (total on [0, 1], total with an offset, or the
  perturbation about the conduction profile, recognised from the wall values and converted
  to the total; T² separately), and that every boundary-layer thickness is defined. Its
  last line is the run's verdict against the resolution criteria ({ref}`resolution-criteria`).
  The PDF: per identity, the series cut into the blocks behind the standard error with
  each block's mean, the {ref}`blocking plot <blocking-plot>` and the running
  $\tau_\text{int}$; the whole run, the MSER-5 statistic over the starts it tries (the first
  half of the record) and the mean against the window start; the profiles; the viscous
  layer against distance from each wall up to twice its thickness, with the wall tangent,
  $\delta_u$ from the slope and from the peak, and the Chebyshev nodes as circles (filled
  inside the layer); then the two resolution pages (the
  second for velocity only: temperature is resolved far more easily except near Pr = 1,
  and its numbers are in the text).

`resources.txt`, `resources.pdf`: **what it cost**
: One line per job from `jobs/jobs.csv` (cluster, nodes, ranks, wall hours, core-hours,
  simulated time, simulated time per wall-hour, seconds per step, stop reason, what the
  post job pruned) and the totals ({ref}`post-processing-cost`). The PDF: core-hours
  against simulated time, and speed per job.

Writing the reports removes the files they replace from older versions (`info.txt`,
`info.pdf`, `profiles.pdf`, `resolution.txt`, `resolution.pdf`), so no stale copy is
left next to them.

## Nusselt and Reynolds numbers

```bash
python -m rbc.analysis.nusselt RUN --t0 auto
```

reads `analysis/` and writes `outputs/nusselt.json`:

- Nu from the three exact identities ({doc}`../theory/nusselt`);
- Re;
- for each, the statistics behind {doc}`../theory/convergence`: section means, the
  overlapping batch-means standard error (and the ordinary batch-means and autocorrelation
  ones for comparison), autocorrelation
  time, effective samples, the section and trend tests, and the correlation of
  neighbouring block means;
- `converged` (the original section rule, reported and flagged) and `converged_stat` (the
  statistical rule, which decides whether the run counts as converged).

`--t0` is the start of the averaging window: a time, or `auto` for the MSER-5 estimate of
the end of the initial transient. `integrity.pdf` shows the scan of the mean against the
window start, which is the check that the choice does not matter.

## Profiles and boundary layers

```bash
python -m rbc.analysis.profiles RUN --t0 T0
```

reads `horizontal_analysis/` and writes the time-averaged profiles (`profiles.npz`) and
the boundary-layer thicknesses and node counts (`profiles.json`); run alone it also draws
`profiles.pdf` (in the pipeline that figure is a page of `integrity.pdf`). The total heat
flux $Nu(z)$ is a check: it is independent of $z$ in a converged run, so its spread
measures how far from stationary the window is ({doc}`../theory/boundary-layers`).

## Spectra

```bash
python -m rbc.spectra.cumulative RUN --time T0
python -m rbc.spectra.compare RUN/..
```

The first writes the time-averaged spectra of one run, the decades table
`spec_range.txt`, `spectra.json` and the cumulative spectra figures; the second overlays
every resolution of the same (Ra, Pr) in `outputs/spectra_compare.pdf` of the parameter
folder ({doc}`../theory/resolution`). The post job runs the first; `analyse.sh` runs the
second for every parameter folder.

Both read `spectra/spectra_s*.h5` written by the simulation, or
`snapshots/snapshots_s*_spectra.h5` recomputed from snapshots ({mod}`rbc.spectra.snapshots`).
A `spectra/` folder holding only the `.npz` files of the old interpolate-and-FFT script is
not used: those assumed Gauss–Lobatto heights, resampled z onto a uniform grid and averaged
shells, so their decades are not comparable. The integrity report says so, and the run's
Nu and profiles are unaffected.

## Resolution tests of one run

```bash
python -m rbc.analysis.resolution RUN --t0 T0
```

writes `outputs/resolution.json` (and, run alone, `resolution.txt` and `resolution.pdf`;
in the pipeline both are part of the integrity report): decades of the x, y and z
marginals separately with bootstrap standard errors, derivative-weighted decades,
pile-up, $k_\text{max}\eta$ per direction, the boundary-layer node counts (vertical only)
and the identity spread. These are screening tests; `--target` sets the decades target
(default 4). See {doc}`../theory/resolution`.

## Comparing the runs of one point

```bash
python -m rbc.analysis.variants RUN/..
```

compares every analysed run in the parameter folder (resolutions, timesteppers, safety
factors, recognised from the labels and `params.conf`) and writes
`<Ra>/<Pr>/outputs/variants.txt`, `variants.pdf` and `variants.json`: Nu of each run, the
difference of each pair with its uncertainty, and the systematic bound of each run
({ref}`resolution-error-budget`). Only runs that pass `converged_stat` are paired; the rest
are listed as not used. {mod}`rbc.collect` (and so `analyse.sh`) runs it for every
parameter folder; the post job does not, since it looks at one run only.

After the folders, {mod}`rbc.collect` sets the resolution criteria from the studies
(the points marked `res_check`) and writes `criteria.txt` next to `results.csv`: the bars,
which study sets each, the flagged and unusable studies, and every production run's margin
and smallest grid; and `outputs/criteria.txt` in every run ({ref}`resolution-criteria`). To
redo them from an existing table without collecting again:

```bash
python -m rbc.analysis.criteria --results results.csv
```

## Choosing the averaging start

`AVG_TIME` in `params.conf` sets it for the post job and for {mod}`rbc.collect`. `auto`
(MSER-5) is a sensible default, and is used when `AVG_TIME` is not set or the run has no
`params.conf` (the Dedalus v2 runs); a number is reproducible and can be chosen from the scan in
`integrity.pdf`. Profiles and spectra always use the start that the Nusselt analysis
settled on, so they agree. The integrity verdict says CHECK if a number starts the window
before the MSER-5 end of the transient.

(post-processing-cost)=
## Cost and history of a run

`resources.txt` has the per-job table; on the command line,

```bash
python -m rbc.resources RUN --jobs
```

prints the number of jobs, simulated time, iterations, mean timestep, wall-clock hours and
core-hours. Jobs recorded in `jobs/jobs.csv` (`outputs/jobs.csv` in older runs, moved
there by the next job) are exact. Older ones are reconstructed from the output files, as
explained in {mod}`rbc.resources`: the wall time is a slight underestimate (start-up is
missing) and the number of ranks is taken from the current `params.conf`.

Slurm's accounting database may still know older jobs:

```bash
sacct -u $USER -S 2020-01-01 -X --format=JobID,JobName%20,Elapsed,NCPUS,CPUTime,State,WorkDir%90
```

How far back it goes depends on each cluster's retention settings, so this may return only
recent jobs.
