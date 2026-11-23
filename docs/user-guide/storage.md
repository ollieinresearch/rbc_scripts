# Storage, archive and quotas

## One working tree, one archive

Every run, whatever it is for (production, resolution check, timestep check), has one
folder `ra*/pr*/<label>` ({doc}`directories`) in two places:

| Copy | Where | Written by | Holds |
|---|---|---|---|
| **working tree** | Trillium {term}`scratch`: `$SCRATCH/ollie_rb_data/3d` | the simulation and post-processing jobs, and `analyse.sh` | everything |
| **archive** | Trillium {term}`project space`: `~/links/projects/rrg-goluskin/ollie/ollie_rb_data/3d` | `archive.sh`, run by hand | the keep list below |

The working tree is where all analysis runs: it is writable from compute jobs, and
`results.csv` sits at its top. The archive is the backed-up copy. Project space is
read-only on Trillium compute nodes, and SciNet asks that it be kept nearly static (every
version of a file there goes to tape), so the archive changes only when you run
`archive.sh`, and the checkpoint in it at most weekly.

Runs made on Fir live on Fir's scratch while they run and are copied to Trillium's
working tree by hand with the Globus web app for now ({ref}`fir-transfer`). Home space is
no longer used for runs.

## Checkpoints on scratch

The post-processing job after every simulation job ({mod}`rbc.housekeeping`) decides
what happens to the checkpoints:

1. **Did the job end cleanly?** Its Slurm state must be `COMPLETED` with exit code `0:0`
   and `stop_reason.txt` must say `finished`, `deadline`, `SIGUSR1` or `memory`. A job
   cancelled before it started changed nothing and is skipped.
2. **Does the newest checkpoint load?** Every task of the newest state set is read in full,
   with the same overlap reader the simulation uses ({mod}`rbc.vast`), and must be finite
   and of the resolution in `params.conf`. The job log says how long this took.
3. **Archive copy.** If `archive/state.h5` is missing or more than 7 days old, that
   checkpoint is written to it as one plain file (one write, no process files). This is
   the only checkpoint that goes to project space; {mod}`rbc.restart` restarts from it
   when `state/` is empty, e.g. for a run copied back from the archive.
4. **Prune.** All but the 2 newest readable state sets are deleted, in write (set-number)
   order, never the one `restart/restart.h5` points to.

If step 1 or 2 fails, nothing is archived or deleted. A line goes into `PRUNE_HOLD` in the
run folder, saying which job, its Slurm state, exit code and stop reason, and why. While
that file exists no post job prunes the run, `submit.sh` prints a warning (it still
submits), and the run's {ref}`integrity report <reports>` says CHECK. Look at the run,
then delete `PRUNE_HOLD`. Either way the job's `pruned` column in `jobs/jobs.csv` says
what happened.

To refresh `archive/state.h5` now, for example when you declare a run converged:

```bash
python -m rbc.housekeeping RUN --archive now        # in a job: it reads the whole state
```

## The archive

```text
$SCRATCH/ollie_rb_data/3d/ra1e8/pr1e-3/576_Gam2_2
  -> ~/links/projects/rrg-goluskin/ollie/ollie_rb_data/3d/ra1e8/pr1e-3/576_Gam2_2
```

**Kept:** `analysis/`, `horizontal_analysis/`, `spectra/`, `outputs/`, `jobs/` (job logs
and `jobs.csv`), `archive/state.h5`, `params.conf`, `run_sim*.sh`, `stop_reason.txt` and
`origin.txt`; and `results.csv` and `results_running.csv` at the top. **Never copied:** `state/`, `restart/`,
`snapshots/`, `watchdog/`, `visualization/`. Snapshots are never deleted by any script
either; delete them yourself once their movies are made.

**Running it.** On a Trillium data-mover node (meant for large copies, and able to write
to project space), with the system `python3`:

```bash
ssh tri-dm1                                           # from a Trillium login node (tri-dm1 to tri-dm4)
bash $SCRATCH/rbc_scripts/shell/archive.sh            # dry run: what would be copied
bash $SCRATCH/rbc_scripts/shell/archive.sh --apply    # copy
```

The archive tree is `~/links/projects/rrg-goluskin/ollie/ollie_rb_data/3d` (`~/links/projects` holds links to your allocations' project
spaces): the default, which `$RBC_ARCHIVE` or a first argument replaces. Read the dry run
first.

**It never overwrites data.** Each file is handled by what may change it:

| Kind | Files | Copied when |
|---|---|---|
| write-once | output sets in `analysis/`, `horizontal_analysis/`, `spectra/` (a finished job's sets never change: every restart starts a new set number); job logs; `origin.txt` | missing from the archive. If the archive's copy differs, it is a **conflict**. |
| job table | `jobs/jobs.csv` | newer on scratch and every job in the archive's copy is still in it; otherwise a conflict |
| derived | `outputs/`, `archive/state.h5`, `params.conf`, `run_sim*.sh`, `stop_reason.txt`, `results.csv`, `results_running.csv` | newer on scratch. If the archive's copy is newer, it is a conflict. |

Conflicts are listed at the end and not copied; you decide each by hand. The report also
lists:

- **runs skipped this time**: a job is running in them (`squeue`), or a file changed in
  the last hour (`--recent-minutes`), so a file might be half-written;
- **folders not archived**: everything in the tree that is not a conforming run folder
  ({doc}`directories`), with the reason, e.g. `192_old`, `temp_restart`, files at the
  Pr level;
- **files and runs only in the archive**: kept there, never deleted;
- **old-style `state/` folders in the archive**, left by the earlier backup scheme. Once a
  run's `archive/state.h5` is archived they can be deleted by hand.

Copies go to a temporary name and are renamed when complete, with modification times
kept, so an interrupted run leaves no partial files under real names.

(fir-transfer)=
## Runs on Fir

Until the transfer is automated, copy Fir runs to Trillium's working tree with the Globus
web app (collections `alliancecan#fir` to `alliancecan#trillium`):

- **Only runs with no job running or queued**, so no file is mid-write.
- **Sync:** "modification time is newer"; **preserve source file modification times**: on
  (otherwise every copy looks newer than the original and later changes are never
  copied); **verify file integrity**: on.
- **Filter:** exclude `state`, `restart`, `snapshots`, `watchdog`, `visualization`;
  `archive/state.h5` still gets through.

Every run has an `origin.txt` naming the cluster it belongs to, written by its first
job. A job on another cluster, and `submit.sh` there, print a warning so that two
clusters never write to the same run. After moving a run on purpose:
`echo trillium > origin.txt`.

## Quotas

Every space has limits on both bytes and number of files. Check often:

```bash
diskusage_report
```

Every job log starts with its output. A job that fills a quota dies in the middle of a
write with an HDF5 error that does not mention space (for example about a byte count
overflowing); see {doc}`../troubleshooting`. What uses the most:

| Output | Size | Kept |
|---|---|---|
| checkpoints | 5 fields × N_x N_y N_z × 8 bytes: 28.5 GiB at 576 | 2 on scratch (more while `PRUNE_HOLD` exists); one plain copy, `archive/state.h5` |
| snapshots | 30 writes of 3 fields per set: by far the largest | until you delete them |
| process-file folders (virtual mode) | one file per rank per set: counts against the file quota | as above |
| analysis, spectra, outputs | small | always |

With `STATE_FREQ=3600` a 12-hour job writes about 12 checkpoints, all but 2 of which the
post job deletes.

## `results.csv` stays private

`results.csv` and `results_running.csv` (and their `.parquet`) are written at the top of the run tree, not in the
repository, so they stay on the clusters and in the archive until the paper is published.
`data/results.csv` is still in `.gitignore` in case a copy is put there.
