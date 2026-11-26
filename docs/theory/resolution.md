# Spectral resolution

A spectral method represents each field by a finite set of coefficients. When the flow is
resolved, the coefficients fall off rapidly with mode number, and the error of anything
computed from the field is set by the size of the coefficients that were left out. The
diagnostics here measure that fall-off, and resolution studies measure its effect on Nu
directly.

## What the spectra are

{mod}`rbc.spectra.core` computes spectra from Dedalus' coefficients without any
interpolation or windowing; its docstring gives the conventions in full. In short:

- each coefficient carries the mean square it contributes to the field ("energy per
  coefficient"), so that summing all of them gives the mean of $f^2$ over the grid
  exactly (a Parseval identity);
- Dedalus' coefficients do not depend on the grid size, so spectra of runs at different
  resolutions coincide at low mode numbers. (An earlier FFT-based script did not divide by
  the number of grid points, which shifted spectra of different resolutions by
  $\log_{10}(N_\text{hi}/N_\text{lo})$ decades.)
- the spectra are sums over bins, never averages, so slopes have their usual meaning.

The spectra saved every `SPEC_FREQ`, for velocity and for the temperature perturbation $b$:

| Name | Binned by | Use |
|---|---|---|
| vertical marginal `nz` | Chebyshev degree $n$, summed over $k_x, k_y$ | truncation in $z$ |
| horizontal marginal `h` | $k_x$ (and $k_y$), summed over the rest; mean of x and y | truncation in $x, y$ |
| horizontal shells `perp` | $\mathrm{rint}\sqrt{k_x^2 + k_y^2}$ | the horizontal cascade |
| 3D index shells `3d` | $\mathrm{rint}\sqrt{k_x^2 + k_y^2 + n^2}$ | an overall picture |
| mean profile `meanz` | Chebyshev degree of the horizontal mean | the mean boundary layers |

The horizontal mean ($k_x = k_y = 0$) is left out of the first four and given its own
spectrum, because it is dominated by the mean temperature profile, which is not a
fluctuation.

## Decades

The **decades** $D$ of a spectrum are $\log_{10}$ of its peak minus the mean of
$\log_{10}E$ over its last three modes ({func}`rbc.spectra.core.decades`). Using the end of
the spectrum, rather than its minimum, matters when energy piles up at the grid scale:
the minimum then lies before the cutoff, and "maximum minus minimum" would report more
decades for a worse-resolved run. `pileup` measures how far the end sits above the
spectrum's lowest stretch; above about 0.1 decades it signals under-resolution.

`D_<field>_<panel>` in `results.csv` is the decades of the time-averaged spectrum, the
conservative number, since the time average of the tail is dominated by the moments when
the small scales are most energetic. `Dmin_*` is the smallest value of any single write,
which shows whether a shortfall is steady or comes in bursts.

### What D says about the error of Nu

Energy is the square of amplitude, so $D$ decades of energy is $D/2$ decades of amplitude.
That much is right, and it is the size of the neglected part of a field relative to its
largest mode. It is not the error of Nu, for two reasons.

**For a given field, ⟨wT⟩ is quadratic.** Split each field into the kept modes and the
neglected tail, $w = w_K + w'$, $T = T_K + T'$. The modes are orthogonal, so
$\langle wT\rangle = \langle w_KT_K\rangle + \langle w'T'\rangle$: the cross terms vanish,
and dropping the tail changes the average by the product of two tails, an energy rather
than an amplitude. Relative to the whole, that is of order $10^{-D}$, not $10^{-D/2}$.
(The "D/2 significant figures" rule of thumb applies the amplitude estimate to Nu, which
is the wrong power.)

**Neither is the real error.** Both estimates assume the kept modes are those of the true
solution. They are not: the truncated equations are a different dynamical system, and
their kept modes differ from the true ones by an amount set by how the missing scales
would have acted on them, not by the size of the tail. That dynamical error is what a
resolution study measures, and it can be much larger than $10^{-D}$. Decades say where
the truncation is; only comparing resolutions says what it costs. {mod}`rbc.plots.resolution`
`decades` plots the measured Nu error of each run against its $D$ for that reason, with
no rule drawn.

## Screening, not a pass mark

Decades are a **screening** diagnostic: they say where truncation is most likely to
matter and which direction limits a run, but they do not measure the error in Nu. Only
comparing runs that differ in resolution (or timestep) does that, and that comparison is
what the error bars on Nu are built from ({ref}`resolution-error-budget`). A run at 3.95
decades is not meaningfully worse than one at 4.00.

{mod}`rbc.analysis.resolution` runs the screening tests of one run and writes
`outputs/resolution.json`; the text and figures are part of the run's
{ref}`integrity report <reports>` (run alone, the module writes them to `resolution.txt`
and `resolution.pdf`):

Decades per direction
: The x, y and z marginals of velocity and temperature are tested separately (the
  horizontal one is not averaged over x and y), so the direction that limits the run is
  named (`D_run_at`). Each $D$ comes with a standard error from a block bootstrap over
  time, the 5th percentile of the single writes, and the pile-up. A direction is `pass`
  if $D$ reaches the target (4 by default, `--target`), `within 2 SE` if $D + 2\,\mathrm{SE}$
  does, `below` otherwise. `D_run` is the smallest over the six. The mean-profile spectrum
  (`meanz`) is reported with a status but does not enter `D_run`.

Derivative-weighted decades `Dk2`
: The decades of $n^2E(n)$. $\langle|\nabla T|^2\rangle$ and $\langle|\omega|^2\rangle$ are
  sums of squared derivatives, whose truncation follows $k^2E$ rather than $E$; this is
  why those identities converge after $\langle wT\rangle$. Exact in $x$ and $y$; a proxy in
  $z$ (with $\zeta=\cos\theta$, $n^2E(n)$ is the spectrum of $\sin\theta\,\partial_\zeta f$).
  Reported, not tested: it is computed from the same spectra as $D$, so it says nothing
  about the dynamical error that $D$ does not.

Dissipation scales
: $\eta = (Pr^2/(Ra(Nu-1)))^{1/4}$ from the exact global dissipation, and the thermal
  scale $\eta\,Pr^{-3/4}$ for $Pr<1$ (Batchelor $\eta\,Pr^{-1/2}$ for $Pr>1$), against the
  largest spacing in each direction: $L/N$ horizontally, the mid-plane spacing of the
  Gauss–Chebyshev grid ($\approx \pi H/(2N_z)$) vertically. $k_\text{max}\eta = \pi\eta/\Delta
  \ge 1$ is the criterion of Grötzbach (1983), $\ge 1.5$ the stricter spectral-DNS one.
  These are volume averages; the local scale in plumes and boundary layers is smaller.
  Rather than a fixed threshold, the bars on $k_\text{max}\eta$ (horizontal and vertical)
  come from the resolution studies ({ref}`resolution-criteria`).

Boundary-layer nodes (vertical only)
: The number of Chebyshev nodes inside the thermal and viscous layers. This says
  nothing about the horizontal directions: they are Fourier, with uniform spacing, and a
  Fourier mode is global, so there is no "node inside the layer" to count. Horizontal
  resolution is judged from the x and y spectra and $\Delta x/\eta$. The count in the
  viscous layer (`n_delta_u_slope`) is one of the measures with a bar set by the
  resolution studies ({ref}`resolution-criteria`); the thermal-layer count is reported only.

Exact identities
: The spread between Nu from $\langle wT\rangle$ and from $\langle|\nabla T|^2\rangle$. In a
  dealiased Galerkin code these identities hold for the truncated system too, so their
  agreement is weak evidence of resolution: an under-resolved run can satisfy them and
  still be wrong.

`screen` in `results.csv` is the status of `D_run`, or `pile-up` if any direction's
pile-up exceeds 0.1 decades.

### Why the marginals and not the 3D shells

The marginals are the right test, and a requirement on the 3D shell spectrum would add
nothing to it:

- **Each marginal measures one truncation.** The vertical marginal's last modes are
  exactly the energy at the highest Chebyshev degrees kept, summed over everything else;
  if it has fallen by 4 decades, the vertical truncation error is small whatever happens
  horizontally. The same holds for the horizontal marginal. Together they bound the
  truncation error in every direction.
- **The 3D shell radius is not a physical scale.** It adds a Fourier wavenumber to a
  Chebyshev degree. A Fourier mode $k$ is a wavelength $L_x/k$ everywhere; Chebyshev degree
  $n$ resolves scales of about $1/n$ in the middle of the layer but about $1/n^2$ near the
  plates. Equal radius therefore mixes very different physical scales, and the tail of the
  shell spectrum is not the energy at "the smallest scale".
- **Shells dilute a slow direction.** At a given radius the shell sums many modes. If one
  direction is under-resolved, its highest modes share their shells with many
  well-resolved modes from the other directions, so the shell spectrum can still look
  steep while one marginal is flat.
- **The last shells are incomplete.** Shells beyond the smallest cutoff along any axis
  contain only some of their modes and drop off artificially, so the spectrum is cut at
  the last complete shell, which is also where the axis cutoffs are.

The 3D shells have more points, so they look smoother, but they carry no information
about truncation that the marginals do not. They remain useful as a picture of the
cascade.

The horizontal mean ($k_x=k_y=0$) is left out of the marginals, and it is where the mean
thermal boundary layer lives. Its spectrum is reported separately (`D_<field>_meanz` in
`integrity.txt` and `results.csv`).

## Resolution studies

At the points marked `res_check` in `cases.csv` (stars on the parameter map) the same
flow is run at several $N_z$. Only these points are studies: a folder that holds several
resolutions for other reasons (a run found under- or over-resolved and redone) still
gives `B_res` ({ref}`resolution-error-budget`) but sets no bar. {mod}`rbc.plots.resolution`:

`study`
: $(Nu-1)/(Nu_\infty-1)$ from each identity, with $Nu_\infty$ from the finest converged
  run (`converged_stat`; runs that are not converged are drawn faint), and the decades,
  against $N_z$. With `criteria.json` present it draws one row per study, with the
  verified run and the dividing line named in the title, a vertical line on the left edge
  of the verified run's marker (that run and everything to its right count as resolved)
  and a ±1% band. Nu from
  $\langle wT\rangle$ usually converges first; the vorticity identity last.

`decades`
: Spectra of the runs nearest 4, 5 and 6 decades, and the Nu error against $D$. It also
  fits $D$ linearly against $N_z$ and prints the $N_z$ needed for each target.

```{dropdown} Why D is linear in N_z
:class-container: derivation

For a field analytic in a neighbourhood of the domain, Chebyshev coefficients decay
geometrically, $|c_n| \sim e^{-an}$, so $\log_{10}E$ at the cutoff falls like
$-2aN_z/\ln 10$ while the peak stays put: $D \approx D_0 + (2a/\ln10)\,N_z$. Fourier
coefficients of a smooth periodic field behave the same way. The fit therefore
extrapolates to the resolution needed for a target, as long as the runs are already in
this exponential regime.
```

(resolution-criteria)=
### From the studies to every run

The studies verify resolution at a few points; {mod}`rbc.analysis.criteria` carries the
result to the rest. It is run by {mod}`rbc.collect` and writes `criteria.txt` and
`criteria.json` next to `results.csv`.

1. **A study** is a point marked `res_check` in `cases.csv`. Its runs are the baseline
   runs (no label suffix) with the timestepper and code version of the finest converged
   run, whatever their CFL safety factor: a coarse run's larger time step only adds to
   its error, so agreement still verifies its resolution. Each coarser converged run is
   compared with the finest one, on Nu from $\langle wT\rangle$, by the equivalence test
   of {ref}`resolution-error-budget`. A marked point with fewer than two converged
   resolutions is listed as not usable, with the reason.
2. **Each comparison is classed** ($\delta$ the difference from the finest run, $\sigma$ its
   standard error, both in % of $Nu - 1$; $\varepsilon$ the tolerance, 1%): `good` if
   $|\delta| + 2\sigma \le \varepsilon$ (the ±2σ interval lies inside ±ε), `bad` if
   $|\delta| - 2\sigma > \varepsilon$ (it lies outside), otherwise `likely good` or `likely bad`
   by $|\delta|$ against $\varepsilon$.
3. **The verified run**, assuming more resolution never hurts, is the cheapest `good` run
   that has a `good` or `likely good` run finer than it (corroboration: one comparison
   alone could be lucky) and no `bad` run finer than it (that would contradict the
   assumption, and is flagged). "Finer" means at least as fine in both $N_z$ and $N_x$:
   with different aspect ratios a run with more modes can still be coarser in one
   direction. Noisy runs (`likely good`, `likely bad`) never block it. The finest `bad` or
   `likely bad` run coarser than it is the **dividing line**; without one the verified run
   is taken as the dividing line and the study is flagged "needs a coarser run" (its bar
   can then only be stricter than needed). A study with no verified run sets no bar.
4. **Its measures** are taken: nodes in the viscous layer (`n_delta_u_slope`), and
   $k_\text{max}\eta$ horizontally (the smaller of x and y) and vertically. Each comes from
   a physical argument whose definition carries the Ra and Pr dependence, which is what
   lets it transfer between points. Decades are not used: they locate the truncation but
   do not measure its cost (above).
5. **The bar** of each measure is its largest value over the studies of the same
   dimension, and `criteria.txt` names the study that sets it. Each run gets
   `crit_<measure>` (its value over the bar), `crit_margin` (the smallest), `crit_limit`
   and `crit_pass`.
6. **The smallest grid** that meets every bar at the run's own Nu and $\delta_u$ is
   `crit_nz_min` (with `crit_nz_by`, the measure that sets it) and `crit_nx_min`. With
   $\eta = (Pr^2/(Ra(Nu-1)))^{1/4}$: horizontally $k_\text{max}\eta = \pi\eta N_x/L$, so
   $N_x \ge \text{bar}\cdot L/(\pi\eta)$; vertically, the smallest $N_z$ whose largest
   Gauss–Chebyshev gap (about $\pi/(2N_z)$, at mid-height) gives $k_\text{max}\eta \ge$ bar,
   and the smallest whose node count inside $\delta_u$ reaches the bar (near a wall the
   nodes sit at $z_j \approx \pi^2(j+\tfrac12)^2/(4N_z^2)$, so the count is about
   $(2N_z/\pi)\sqrt{\delta_u}$). Both are found by search on the actual grid, so they match
   what is tested. A first, coarse run at a new point gives its Nu and $\delta_u$, and so
   the floor for the benchmark (`RES_FLOOR` in `bench.conf`); rounding to a size the
   process mesh divides is {mod}`rbc.plan`'s.

The strictest value is used, not that of the nearest study, because (Ra, Pr) has no
meaningful distance; and not the loosest, which would assume the measure captures
everything that changes between points. Being at least as resolved as every verified run
assumes only that the measures do not get easier to satisfy elsewhere.

Each noisy comparison gets an action with the averaging it needs, if $\delta$ holds and
both runs are averaged $f$ times longer ($\sigma \propto 1/\sqrt T$): a `likely good` run
becomes `good` once $\sigma \le (\varepsilon - |\delta|)/2$, so
$f = (\sigma / ((\varepsilon - |\delta|)/2))^2$, "longer averaging (≈f×)"; a `likely bad` run is
"probably under-resolved", and $f = (\sigma/((|\delta| - \varepsilon)/2))^2$ confirms it. The
study's flags group them by what deciding them could change: **could verify the study**,
**could lower the bar** (a `likely good` run not finer than the verified one), **would
confirm the dividing line** (a `likely bad` dividing line), or **would not change the
bar**, so averaging time goes where it matters. Other flags: **needs a coarser run**, **contradiction** (a `bad` run finer than a
`good` one) and **no verified run**.

Every run gets `outputs/criteria.txt`, the overview of that run: convergence (and the flag
when `converged_stat` passes but the thirds check fails), whether it is the production
run, its role in a study at its point, each measure against its bar, the verdict, the
smallest grid and its systematic bound. {mod}`rbc.collect` writes it for every run; the
post-processing job rewrites it for its run against the bars of the last `criteria.json`,
and puts the verdict on the last line of `integrity.txt`. The bars change only when
`rbc.collect` runs again, and the file names their date.

Nu decides which runs count as verified, but the bars are on resolution measures, because
an under-resolved run can still give a converged-looking Nu
([Kooij et al. 2018](https://arxiv.org/abs/1802.09054) find this for deliberately
under-resolved Nek5000 runs).

(resolution-error-budget)=
## Error bars on Nu

Nu has two kinds of error, kept separate:

- **statistical**: the standard error of the time mean (`Nu_se`, {doc}`convergence`).
  It is random and shrinks with longer averaging;
- **systematic**: the bias from truncation and timestepping. It is not random: rerunning
  longer does not reduce it, and it may have the same sign at neighbouring points.

{mod}`rbc.analysis.variants` measures the systematic part by comparing the runs of one
(Ra, Pr) folder, whatever they are: different resolutions, timesteppers or CFL safety
factors ({doc}`../user-guide/directories` has the naming). For a pair,

$$
\delta = Nu_b - Nu_a, \qquad \sigma_\delta = \sqrt{SE_a^2 + SE_b^2}, \qquad
B = |\delta| + 2\sigma_\delta,
$$

and $B$ is a 95% upper bound on the bias of the coarser run. Only runs that pass
`converged_stat` are paired; the others are listed as not used.

A pair **agrees** (`good`) when $B \le \varepsilon\,(Nu - 1)$, with $\varepsilon = 1\%$ by
default (`--tol`): the confidence interval of $\delta$ lies inside $\pm\varepsilon$. This is
an equivalence test, the two one-sided tests of Schuirmann (1987). "$|\delta| \le
2\sigma_\delta$" instead tests whether a difference can be detected; a short, noisy pair
passes it whatever the bias, so it rewards noise. "$|\delta| \le \varepsilon$" alone ignores
the noise. The equivalence test asks for what is wanted: evidence that the bias is small.
A pair is `bad` when $|\delta| - 2\sigma_\delta > \varepsilon$ (shown to differ), and
otherwise `likely good` or `likely bad` by the point estimate.

The tolerance follows from the exponents. A relative bias of at most $\varepsilon$ at each end
of a secant over $h$ decades moves it by at most $2\varepsilon/(h\ln10)$
({ref}`resolution-exponent-bias`): 0.0087 along a slice and 0.017 for a Pr secant at
$\varepsilon = 1\%$, about a fifth of the effects being measured (0.05 in slice exponents,
0.1 per decade in α; {doc}`convergence`). It is also the usual convention: grid refinement
is commonly judged sufficient when Nu changes by less than 1%.

The test sets a floor on how well a pair must be averaged: at $\delta = 0$ it needs
$2\sqrt2\,SE \le \varepsilon$, so $SE \lesssim 0.35\%$ of $Nu - 1$ for both runs. Runs at the
limit of `converged_stat` (0.5%) cannot be shown to agree at 1%; a study pair that comes out
`likely good` needs longer averaging, not a looser tolerance.

Resolution pairs
: Baseline runs with the same timestepper and code version, whatever their safety factor
  (for the reason given under {ref}`resolution-criteria`; it also lets runs whose safety
  factor is unknown pair with the rest). Runs with a timestepper or safety suffix form
  groups of their own. Each is compared with the finest of its group, which takes the
  bound from its comparison with the next coarser run. For
  the finest run this is conservative: with exponential convergence its own error is a
  small fraction of that difference.

Timestep pairs
: Runs on the same grid with a different timestepper or safety factor, compared with
  the baseline (the label without a suffix). A timestep variant inherits the baseline's
  resolution bound; a run without a timestep pair inherits the largest timestep bound
  measured with its stepper and safety factor on the same or a coarser grid (with a
  CFL-limited step, dt shrinks as the grid is refined).

The bounds add linearly, $B_\text{sys} = B_\text{res} + B_{dt}$, because they are biases,
not independent random errors. Note the floor: when two runs agree, $B$ is still about
$2\sqrt2\,SE$, so a tight systematic bound needs both runs averaged long enough.

Points without a comparison have no bound: `Nu_sys` is `B_sys` where measured and
empty elsewhere. Nothing is estimated; the resolution of those points rests on the
criteria ({ref}`resolution-criteria`).

(resolution-exponent-bias)=
### Propagation to exponents

Every exponent estimate (two-point secants, cell centres, row fits, surface fits, slopes
of the compensated plots) is linear in $L = \log_{10}Q$, $\hat\gamma = \sum_i g_iL_i$. A bias
of at most $b_i = B_i/(Q_i\ln10)$ in each $L_i$ then moves it by at most

$$
\Delta\gamma \le \sum_i |g_i|\,b_i,
$$

whatever the signs and correlations of the biases. That is the systematic error bar on
exponents ({mod}`rbc.analysis.exponents`). It is a worst case: biases of one sign at every
point leave a slope unchanged, and the bound assumes the opposite. For a two-point secant
over $h$ decades between points with relative bound $r = B/Q$ it is $2r/(h\ln 10)$: with
$r = 1\%$ and $h = 1/2$, 0.017. Short steps make large systematic bars.

`criteria.txt` prints `r_max`, the largest bound of a study's verified run, and the two
worst cases from it: $0.87\,r_\text{max}$ along a slice and $1.74\,r_\text{max}$ for a Pr
secant. This is the systematic error a run that passes the criteria is assumed not to
exceed. It is printed, not drawn: figures show the statistical bar by default, and
`--errorbars all` adds whiskers only where a bound was measured
({doc}`../user-guide/figures`).

### What not to do about a small shortfall

Filters, hyperviscosity or a larger dealiasing factor all change the equations being
solved or only hide the tail; none reduces the error of Nu. Changing the timestepper or
CFL safety factor changes only the time error, which the timestep pairs measure. If a run
is short of decades, the remedy is resolution, or a resolution pair that shows it does not
matter.

## Spectra at a glance

- `outputs/cumulative_spectra_velocity.pdf` and `..._temperature.pdf`: the four panels of
  one run, time-averaged, with the 5–95% range over time;
- `outputs/decades_timeseries.pdf`: $D(t)$ of every write;
- `outputs/spec_range.txt`: the table of all decades;
- `outputs/integrity.txt`, `integrity.pdf`: the screening tests of one run, with its
  convergence statistics;
- `<Ra>/<Pr>/outputs/variants.txt`, `variants.pdf`: every run of one point compared, with
  the bounds;
- `criteria.txt` (next to `results.csv`): the studies, the bars, `r_max`, and the margin and
  smallest grid of every production run; `outputs/criteria.txt` in each run, its own overview;
- `<Ra>/<Pr>/outputs/spectra_compare.pdf`: every resolution of one point overlaid. The
  curves should lie on top of each other at low mode numbers and peel off one by one at
  their cutoffs; if they disagree at low mode numbers, those modes are under-resolved in the
  coarser runs.
