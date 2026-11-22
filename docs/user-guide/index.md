# User guide

How the pieces of the workflow fit together, and how to use each one. The life of a run:

1. **Set up** a run directory with `params.conf` and a job script
   ({doc}`directories`, {doc}`parameters`).
2. **Submit** from a login node with `submit.sh`, which queues the simulation and a
   dependent post-processing job ({doc}`running`).
3. **Run.** The simulation starts fresh or from a checkpoint ({doc}`restarts`), writes
   output, and stops itself before the time limit with a final checkpoint
   ({ref}`graceful-stop`).
4. **Post-process.** One-node job after each simulation job: if the job ended cleanly and
   the newest checkpoint loads, old checkpoints are pruned (otherwise `PRUNE_HOLD`); then
   Nu, Re and convergence, profiles, spectra and resolution, written up as the
   observables, integrity and resources reports ({doc}`post-processing`, {doc}`storage`).
5. **Repeat** 2–4 until the integrity report says OK and the run is resolved
   ({doc}`../theory/convergence`, {doc}`../theory/resolution`).
6. **Collect.** `analyse.sh`, when you want it: every run becomes a row of `results.csv`,
   and the runs of each (Ra, Pr) are compared ({doc}`cases-and-results`).
7. **Archive.** `archive.sh` on a data-mover node copies the keep list to project space,
   never overwriting anything ({doc}`storage`).
8. **Figures** for the paper ({doc}`figures`) and, from snapshots, `vis.sh` for movies
   ({doc}`visualization`).

Fir and Trillium differ in a few places, all collected in {doc}`clusters`.

```{toctree}
:maxdepth: 1

workflow
directories
parameters
running
restarts
storage
post-processing
cases-and-results
figures
visualization
clusters
```
