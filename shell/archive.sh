#!/bin/bash
# Copy the run tree's keep list to the archive on project space (rbc.archive). Run it by
# hand on a data-mover node, not as a job: project space is read-only on Trillium compute
# nodes, and data movers are meant for large copies.
#     ssh tri-dm1     # (tri-dm1 to tri-dm4) from a Trillium login node
#     bash $SCRATCH/rbc_scripts/shell/archive.sh DEST            # dry run: report only
#     bash $SCRATCH/rbc_scripts/shell/archive.sh DEST --apply    # copy
# DEST is the archive's run tree, ~/links/projects/rrg-goluskin/ollie/ollie_rb_data/3d. Needs
# only python3 from the system (standard library), no modules or venv.
SCRIPTS_PATH=${SCRIPTS_PATH:-$SCRATCH/rbc_scripts}
SRC=${RBC_RUNS:-$SCRATCH/ollie_rb_data/3d}
[[ -n $1 && $1 != -* ]] || { echo "usage: archive.sh DEST [--apply] [--verbose]"; exit 2; }
PYTHONPATH=$SCRIPTS_PATH${PYTHONPATH:+:$PYTHONPATH} python3 -m rbc.archive "$SRC" "$@"
