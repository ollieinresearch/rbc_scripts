# Paper figures

Every figure is one module of {mod}`rbc.plots`, reading `results.csv` (at the top of the
run tree, {data}`rbc.cases.RESULTS_CSV`) and `data/cases.csv`, and writing a PDF to
`figures/` (and a PNG with `--png`).

```bash
python -m rbc.plots.all --png        # all of them
python -m rbc.plots.all --results nusselt.csv   # Nu figures from a simple Ra,Pr,Nusselt file
python -m rbc.plots.all --results $SCRATCH/ollie_rb_data/3d/results_running.csv   # preview: every point, running ones included
```

Every figure takes `--results`, which may also be a simple three-column file
({ref}`simple-results`), or `results_running.csv` to include the points still running
({ref}`results-running`).

(errorbars)=
## Error bars

Figures of Nu and of exponents (scaling, fixed, Pr decay, reduced, exponents, and
`rbc.plots.all`) take `--errorbars`:

`stat` (default)
: a capped bar of ±1 standard error.
`all`
: also a thin whisker out to ±(standard error + systematic bound), the bound being
  `Nu_sys`, measured from resolution and timestep pairs ({ref}`resolution-error-budget`);
  fitted slopes and means are quoted as $m \pm \text{stat} \pm \text{sys}$, and the CSVs
  have `*_sys` columns.
`none`
: no bars, and no ± in the legends.

The systematic part of an exponent is a worst-case bound, so it is usually much larger than
the statistical one, especially for two-point secants over short steps. It is drawn only
where every point used has a measured bound; nothing is estimated. The systematic error of
the other points is covered by the resolution criteria, whose exponent worst case is
printed in `criteria.txt` ({ref}`resolution-criteria`).

Figures are made at the size they will be printed, for inclusion at 100% in LaTeX: widths
are fractions of `rbc.style.TEXTWIDTH_IN`, the one number to match to the journal's text
width. Text is typeset with LaTeX where it is installed (`--no-tex` turns this off).
Each figure below links to its example in the {doc}`../gallery/index`.

(expense-colours)=
## Colours: cheap red to expensive purple

Every figure that colours runs, curves or slices by a parameter uses one ordering
({mod}`rbc.style`): the spectrum, red, orange, yellow, green, blue, purple, from the
cheapest runs to the most expensive. Higher Ra, lower Pr and, along a slice family, lower
$Pr_0$ are more expensive. Each value has a fixed colour, the same in every figure
(`rbc.style.EXPENSE_LEVELS`):

| Parameter | Levels, cheapest first | Colours |
|---|---|---|
| $Ra$ | $10^5, 10^6, \dots, 10^9$ | red, yellow, green, blue, purple |
| $Pr$ | $1, 10^{-0.5}, \dots, 10^{-3.5}$ | red, orange, yellow, pale green, green, light blue, blue, purple |
| $Pr_0$, $Pr \propto Ra^{-1/2}$ | $10^1, \dots, 10^{-3}$ | dark red, then as for $Pr$ |
| $Pr_0$, $Pr \propto Ra^{-1}$ | $10^2, \dots, 10^{-1.5}$ | as for $Pr$ |

Things ranked only within one figure, such as the resolutions of one point or the runs of
a joint PDF, take Tol's set for that many colours, red first. Markers change with the value
too, so colour is never the only cue. Continuous fields, such as the contours, keep an
ordinary colormap.

The colours are Paul Tol's discrete rainbow (Tol 2021, *Colour schemes*, SRON technical
note SRON/EPS/TN/09-002, figure 22), used as given rather than interpolated. A rainbow
interpolated through evenly spaced hues, as an earlier version did, has neighbours of
nearly the same lightness, and red–orange and yellow–green then differ only by a small
change of hue, which is hard to see and, for the 1 in 12 men with red–green colour
blindness, invisible: the worst pair of neighbours was 1 unit apart in CAM02-UCS under
simulated deuteranopia, about the smallest difference anyone can see. Tol picked his
colours at equal steps along a curve in a perceptually uniform space, alternating light
and dark, so neighbours differ in lightness as well as hue; the closest pair of neighbours
in the $Pr$ set is about 16 units apart under simulated deuteranopia or protanopia, and 18
with normal vision. Crameri, Shephard & Heron (2020, *Nat. Commun.* 11, 5444) explain why
lightness, not hue, has to carry the order.

Two of Tol's colours, yellow and pale green, are too light for a thin line on white, so
markers have an edge in a dark shade of their colour, and pale lines and open markers get
a thin dark outline ({func}`rbc.style.line_kw`, {func}`rbc.style.marker_kw`).
Transparency would not help: it moves every colour towards the white page, making
neighbours more alike, and overlapping points mix into colours that are in no legend.

## Parameter map

{mod}`rbc.plots.param_grid` ({ref}`example <sphx_glr_gallery_auto_examples_plot_param_grid.py>`)

Every point of `cases.csv`: filled circles finished, open circles running, stars
resolution studies, and the slices as coloured lines. `--ra-inv` adds the
$Pr \propto Ra^{-1}$ slices (dashed); `--span finished` stops each line at its last
finished point.

## Compensated Nu and Re along slices (figures A and B)

{mod}`rbc.plots.scaling` ({ref}`example <sphx_glr_gallery_auto_examples_plot_scaling.py>`)

Nu (or $Nu-1$, or Re) divided by the power of Ra that the reference law predicts along
each slice, so the prediction is a horizontal line and the fitted slope $m$ is the
departure from it. The reference law $Q \sim Pr^\alpha Ra^\beta$ defaults to the
Shishkina–Lohse values; `--alpha` and `--beta` change it. `--fit quadratic` adds a
drifting-exponent fit; `--family -0.5 -1` draws both families. How the slices are placed
vertically is `--norm`, discussed in {doc}`../theory/normalization`.

```bash
python -m rbc.plots.scaling --q Nu --norm law
python -m rbc.plots.scaling --q Re
```

## Nu − 1 at fixed Ra or fixed Pr (figure D)

{mod}`rbc.plots.fixed` ({ref}`example <sphx_glr_gallery_auto_examples_plot_fixed.py>`)

Top, $Nu-1$ against Pr with one curve per Ra; bottom, against Ra with one curve per Pr,
each with a one-column legend beside it. `--slopes` puts each curve's single fitted
exponent in its legend (a summary only, since the curves bend); `--lit` overlays published
data from a CSV.

On the raw plot every curve rises by several decades, so differences of a few hundredths
in exponent cannot be seen. `--norm` divides them out against a reference law
$Nu - 1 \sim Pr^\alpha Ra^\beta$, by default the one power law fitted to all points
(`--ref sl` for Shishkina–Lohse, or `--alpha`, `--beta`), and `--fit linear|quadratic`
draws a fit through each curve instead of joining the points. Two of these are made by
`rbc.plots.all`:

`--norm comp --fit quadratic`
: Compensated by the plotted parameter: $(Nu-1)/Pr^\alpha$ against Pr, $(Nu-1)/Ra^\beta$
  against Ra. A curve is flat where its exponent equals the reference one, so curvature
  (an exponent that drifts) is easy to see, and the curves stay apart, one per level. The
  legend gives $m$, the departure from the reference exponent at the middle of each
  curve. Curves of fewer than four points get a straight fit.

`--norm collapse --fit linear`
: Divided by the fixed parameter instead: $(Nu-1)/Ra^\beta$ against Pr,
  $(Nu-1)/Pr^\alpha$ against Ra. If $Nu - 1$ is a product $f(Pr)\,g(Ra)$ the curves fall
  on top of one another, on the dashed line $C\,Pr^\alpha$ (or $C\,Ra^\beta$) of the
  reference law. A curve off the bundle is a level that does not follow the others; the
  slopes are the curves' own exponents, unchanged by the division.

The others: `--norm law` divides by the whole law, so every curve would be the dashed
horizontal line (the collapse with its trend removed, magnifying departures but crowding
the curves); `--norm common` divides each curve by its own geometric mean over the values
all curves share, with no reference law at all. Each choice writes its own file, named
after it (`fixed_Num1_pr_ra_comp_fit_quadratic.pdf`), with the slopes in a matching CSV.

```bash
python -m rbc.plots.fixed --slopes --norm comp --fit quadratic
python -m rbc.plots.fixed --slopes --norm collapse --fit linear --ref sl
```

## How Nu − 1 decays with Pr

{mod}`rbc.plots.pr_decay` ({ref}`example <sphx_glr_gallery_auto_examples_plot_pr_decay.py>`)

Top, $(Nu-1)/(Nu-1)_{Pr=1}$ against Pr, one curve per Ra: every curve ends at (1, 1), so
only the shape of the Pr dependence is compared and Ra drops out. Bottom, the local exponent
$\alpha = d\log(Nu-1)/d\log Pr$ from neighbouring Pr at each Ra, with the Pr exponents of
guides at 1/4, 1/3 and 1/2 (the last is $\text{IV}_l$, the low-Pr Grossmann–Lohse regime
whose Pr exponent equals that of the low-Pr ultimate law). `--pr-comp c` multiplies the
top panel by $Pr^{-c}$, so a curve that follows $Pr^{c}$ is flat; `plots.all` draws it
both without and with `--pr-comp 0.25`. A curve whose local exponent
climbs past all of them as Pr falls is leaving those turbulent regimes: Nu − 1 is heading
towards 0 as convection weakens. A Ra with no run at the reference Pr (`--ref-pr`, log10,
default 0) is left out and listed, never extrapolated. The local exponents are also written
to a CSV.

```bash
python -m rbc.plots.pr_decay
python -m rbc.plots.pr_decay --ref-pr -0.5 --guides 0.2 0.5
```

## Nu − 1 and Pe against Ra Pr

{mod}`rbc.plots.ra_pr`

Tests whether Nu − 1 and $Pe = Re\,Pr$ depend on Ra Pr alone, as they do in the
$Pr\to0$ limit of Grossmann–Lohse theory. With the Stevens et al. (2013) prefactors,
the GL equations at fixed Ra Pr lose their viscous boundary-layer term as $Pr\to0$ (its
share of the kinetic dissipation is about $3.2\,Re^{-1/2}$) and reduce to

$$
(Nu-1)\,Ra\,Pr = c_2 Pe^3, \qquad Nu-1 = c_3 Pe^{1/2} + c_4 Pe,
$$

a one-parameter family that runs from $\text{II}_l$ ($Nu-1\sim(Ra\,Pr)^{1/5}$,
$Pe\sim(Ra\,Pr)^{2/5}$) to $\text{IV}_l$ (both $\sim(Ra\,Pr)^{1/2}$). Top row:
$(Nu-1)/(Ra\,Pr)^{1/2}$, which is $\langle wT\rangle$ in free-fall units, and
$Pe/(Ra\,Pr)^{1/2} = u_\text{rms}/U_f$, against Ra Pr, coloured by Pr; both are constant
in $\text{IV}_l$. The dashed curve is the limit above: for Nu it has no free parameter;
for Pe its prefactor is fitted to the points with $Pr \le 10^{-1.5}$ (`--fit-pr-max`),
because our Re is an rms value and GL's a wind Reynolds number. Bottom row: the local Ra
exponent at fixed Pr (circles: $\beta$, $\gamma_4$) and the local Pr exponent at fixed Ra
(squares: $\alpha$, $\gamma_3+1$), each a secant placed at its midpoint in Ra Pr and
coloured by the midpoint's Pr. Where the quantity depends on Ra Pr alone both equal its
slope against Ra Pr, so circles and squares fall on one curve; the dashed curve is the
limit's slope, the grey lines its asymptotes. `--no-gl` leaves the GL curves out.

```bash
python -m rbc.plots.ra_pr
python -m rbc.plots.ra_pr --fit-pr-max -2
```

## How Nu − 1 and Re Pr grow with Ra and decay with Pr

{mod}`rbc.plots.growth_decay` ({ref}`example <sphx_glr_gallery_auto_examples_plot_growth_decay.py>`)

Not drawn by `plots.all` ({mod}`rbc.plots.ra_pr` replaces it). Four panels for $Q = Nu-1$, or $Q = Re\,Pr$ with `--q Re`. The right column is the
Pr-decay figure: $Q/Q_{Pr=1}$ against Pr, one curve per Ra, with the local Pr exponent
below it. The left column does the same along Ra: each fixed-Pr curve divided by its value
at the smallest Ra of the grid (`--ref-ra` to change it), so every curve starts at 1 on
the left edge; a Pr without a run there is left out and listed. For display only, the left
column is also divided by $(Ra/Ra_\text{ref})^{c}$ (`--ra-comp`; 1/3 for $Nu-1$, where the
high-Ra data settle, and 0 for $Re\,Pr$), so a flat curve means a local exponent of $c$.
The bottom panels always show the exponents of $Q$ itself: $\beta$ and $\alpha$ for
$Nu-1$, and $\gamma_4$ and $\gamma_3+1$ for $Re\,Pr$ (Shishkina & Lohse 2024 notation,
$Re \sim Pr^{\gamma_3}Ra^{\gamma_4}$).

Guides: the low-Pr Grossmann–Lohse exponents ($\text{I}_l$, $\text{II}_l$, $\text{IV}_l$;
for $Re\,Pr$ the Pr guides are the Re exponents plus 1) and, on both $Nu-1$ panels, 1/3.
`--compensated` adds the local Ra exponent of the Shishkina–Lohse prediction
$Nu \sim Pr^{1/2}Ra^{1/2}/(\log Ra)^2$, which is $1/2 - 2/\ln Ra$ (0.326 at $10^5$, 0.376
at $10^7$, 0.403 at $10^9$); it is defined for $Nu-1$ only.

```bash
python -m rbc.plots.growth_decay
python -m rbc.plots.growth_decay --compensated
python -m rbc.plots.growth_decay --q Re
```

## Nu − 1 against Ra Pr^a along slices

{mod}`rbc.plots.reduced` ({ref}`example <sphx_glr_gallery_auto_examples_plot_reduced.py>`)

One column per slice family (`--family`, default $-1/2$ and $-1$), slices with at least
three points (`--min-points`), against $x = Ra\,Pr^{a}$: $Ra\,Pr^{-1/2}$ for
$Pr \propto Ra^{-1/2}$, and $Ra/Pr = Re_\text{ff}^2$ for $Pr \propto Ra^{-1}$
(`--pr-power` sets the power of Pr for every family).

The top row is the compensated scaling plot of {mod}`rbc.plots.scaling` with $x$ in place
of Ra: the same straight-line fits (`--fit linear quadratic`), normalizations (`--norm`)
and legend of fitted slopes. Nu − 1 is divided by the power of $x$ the reference law
$Nu - 1 \propto Pr^\alpha Ra^\beta$ predicts along the slice (`--alpha`, `--beta`; default
the Shishkina–Lohse values 1/2, 1/2), so the prediction is a horizontal line. Along a slice
$\log x = (1 + a^2)\log Ra + \text{const}$, so that power is $(\beta + a\alpha)/(1 + a^2)$:
$x^{1/5}$ for $Pr \propto Ra^{-1/2}$ (the same compensation as $Ra^{1/4}$ in the scaling plot,
up to a constant per slice), and $x^0$ for $Pr \propto Ra^{-1}$, along which the reference law
predicts a constant. A slope fitted against $x$ is the one against Ra divided by
$1 + a^2$ (−0.021 against −0.026 for one slice, say).

The bottom row is the local exponent $\gamma$ of $Nu - 1 \sim c\,x^\gamma$: two-point
secants (markers), for slices of four points or more the derivative of a quadratic fit
(dotted), and each straight-line fit of the top row as a pale band over its slice. The
dashed line is the reference law's value, the dash-dotted one the value from one power law
fitted to all points. `--min-q 1` leaves out weakly convecting points. The fitted slopes
are also written to a CSV. What γ measures, and what it cannot, is derived in
{ref}`reduced-exponent`.

```bash
python -m rbc.plots.reduced
python -m rbc.plots.reduced --family -1 --fit linear quadratic
python -m rbc.plots.reduced --pr-power -1 --norm common
```

## Local exponents

{mod}`rbc.plots.exponents` ({ref}`example <sphx_glr_gallery_auto_examples_plot_exponents.py>`)

The local exponents α and β of $Nu - 1 \sim Pr^\alpha Ra^\beta$, each against Ra and
against Pr. Two-point estimates from the same row (constant Pr, or constant Ra) are joined,
so each row's trend can be followed. An estimate between two rows of runs (a secant across
rows, or a cell centre) has both rows' colours: a marker half in each, a line dashed in one
with gaps in the other. The panel title is the mean of the estimates; the flatness fits
({ref}`below <exponents-flatness>`) are printed. `--surface 2` prints the comparison of surface fits (`--draw-surface`
also draws one); `--min-q 1` leaves out estimates that use a run with $Nu - 1 < 1$, where
local exponents stop meaning much. Method and interpretation:
{doc}`../theory/exponents`.

## Boundary layers (figure F)

{mod}`rbc.plots.boundary_layers` ({ref}`example <sphx_glr_gallery_auto_examples_plot_boundary_layers.py>`)

`ratio`: $\delta_u/\delta_T$ against Pr with the Prandtl–Blasius asymptotes, and the
number of Chebyshev nodes inside the viscous layer. `grid --points "5 0" "8 -3"`: near-wall
profiles with every node drawn (needs the runs' `profiles.npz`).

## Resolution (figure H)

{mod}`rbc.plots.resolution` ({ref}`example <sphx_glr_gallery_auto_examples_plot_resolution.py>`)

`study`: one row per resolution study (read from `criteria.json`; without it, every point
with several resolutions): $(Nu-1)/(Nu_\infty-1)$ from each identity against $N_z$, where
$Nu_\infty$ is Nu from $\langle wT\rangle$ in the finest converged run, with a shaded ±1%
band. Only converged runs are drawn, one per $N_z$: the reference, verified or dividing run
where one is at that $N_z$, else the one with the smallest relative standard error. The
title names the reference, the verified run and the dividing line (the coarser bad run); a
vertical line on the left edge of the verified run's marker shows that run and everything
to its right count as resolved. The y-limits fit $\langle wT\rangle$,
$\langle|\nabla T|^2\rangle$ and the band but stay within [0.98, 1.05]; values beyond them
are hollow arrows at the edge, in the identity's colour. `decades --point "6 -2"`: spectra of
the runs nearest 4, 5 and 6 decades, and the Nu error against decades with the
$10^{-D/2}$ rule. See {doc}`../theory/resolution`.

## Contours over the parameter plane (figure I)

{mod}`rbc.plots.contour` ({ref}`example <sphx_glr_gallery_auto_examples_plot_contour.py>`)

Filled contours of $\log_{10} Nu$ (or Re, or a compensated Nu with `--comp`) over
(Ra, Pr), interpolated on a triangulation of the runs; nothing is drawn outside their
convex hull. `--smooth` uses a smooth cubic interpolant, which can overshoot where runs
are sparse.

## Local-exponent maps

{mod}`rbc.plots.exponent_map`

The local exponents $\beta = \partial\log(Nu-1)/\partial\log Ra$ and
$\alpha = \partial\log(Nu-1)/\partial\log Pr$ (with `--q Re`, $\gamma_4$ and $\gamma_3$
of Re) as filled contours over (Ra, Pr), in discrete bands of `--step` (default 0.05 for
Nu − 1, 0.025 for Re). Each exponent is a secant between neighbouring runs along one axis,
placed at their midpoint (black dots, labelled unless `--no-values`); the runs are grey
crosses, since a single run has no derivative.

The third panel is $\beta-\alpha$ (for Re, $\gamma_4-\gamma_3-1$): zero where the quantity
(Nu − 1, or $Pe = Re\,Pr$) is locally a function of Ra Pr alone (see
{mod}`rbc.plots.ra_pr`). Both exponents are evaluated at the same spot: at each run with
neighbours on both sides along both axes (centred secants between the neighbours, squares)
and at the centre of each cell of four runs (each exponent the mean of the cell's two
secants, diamonds). Both are exact linear combinations of $\log Q$ at the runs, so the
standard error (from `Nu_se` or `Re_se`) accounts for runs shared by the two exponents.
The bands are symmetric about zero, and regions where the difference is within twice its
error of zero are hatched. The bands are
interpolated on a Delaunay triangulation of the midpoints, with triangles whose edges are
longer than `--max-edge` grid spacings masked, so nothing is drawn across gaps. A band
edge is only as good as the secants either side of it: where the dots are sparse, read
the labelled values rather than the contour position.

```bash
python -m rbc.plots.exponent_map
python -m rbc.plots.exponent_map --q Re --step 0.1
```

## Adding a figure

See {ref}`adding-a-figure`.
