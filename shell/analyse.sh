#!/bin/bash
#SBATCH --output=analyse_%j.out
#SBATCH --time=02:59:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --mem=0
#SBATCH --account=rrg-goluskin
#SBATCH --job-name=analyse

# Analysis over the whole run tree, submitted by hand from a login node:
#     cd $SCRATCH/ollie_rb_data/3d && sbatch $SCRATCH/rbc_scripts/shell/analyse.sh [ROOT] [collect options]
# ROOT defaults to $SCRATCH/ollie_rb_data/3d. Brings every run's outputs/ up to date
# (rbc.collect redoes only what is older than the data, unless --recalculate), compares
# the runs of each (Ra, Pr) (variants and spectra), and writes ROOT/results.csv. The list
# of skipped folders at the end of the log is everything not analysed, with the reason.
# Not tied to one run, so it reads no params.conf: the paths below are its defaults.

ROOT=$SCRATCH/ollie_rb_data/3d
if [[ -n $1 && $1 != -* ]]; then ROOT=$1; shift; fi
export SCRIPTS_PATH=${SCRIPTS_PATH:-$SCRATCH/rbc_scripts}
export ENV_PATH=${ENV_PATH:-$SCRATCH/ded3}
export C=1
source "$SCRIPTS_PATH/shell/setup.sh"
load_modules
export OMP_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1

python3 -m rbc.collect "$ROOT" --jobs "${SLURM_CPUS_PER_TASK:-8}" "$@"
for d in "$ROOT"/ra*/pr*/; do
    (( $(find "$d" -mindepth 2 -maxdepth 2 -type d -name spectra | wc -l) >= 2 )) || continue
    python3 -m rbc.spectra.compare "$d" || echo "spectra comparison failed in $d"
done
