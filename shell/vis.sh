#!/bin/bash
#SBATCH --output=jobs/job_vis_%j.out
#SBATCH --time=02:59:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --mem=0
#SBATCH --account=rrg-goluskin
#SBATCH --job-name=vis

# Snapshot figures and movies, only when you ask for them. Submit from the run directory:
#     sbatch $SCRIPTS_PATH/shell/vis.sh render            # 3D render movie with spectra (plot_snapshots)
#     sbatch $SCRIPTS_PATH/shell/vis.sh slices            # horizontal slices of this run (plot_slices)
#     sbatch $SCRIPTS_PATH/shell/vis.sh compare RUN ...   # slices of several runs side by side
# Needs snapshots/ (SNAPSHOTS=1 in params.conf when the run was made) and the vis env.
# Output goes to visualization/.
source params.conf
source "$SETUP_PATH"
source "$WORKFLOW_PATH"

load_modules_plotting
what=${1:-render}
shift || true
case $what in
    render)  plot_snapshots ;;
    slices)  plot_slices ;;
    compare) plot_compare_slices "$@" ;;
    *) echo "vis.sh: unknown figure '$what' (render, slices or compare)"; exit 1 ;;
esac
