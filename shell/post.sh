#!/bin/bash
#SBATCH --output=jobs/job_post_%j.out
#SBATCH --time=00:59:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=192
#SBATCH --mem=0
#SBATCH --account=rrg-goluskin

# Queued by submit.sh (or submit_post) to start when the simulation job ends, whatever its
# exit state, in the run directory and named post_<simulation job ID>. By hand:
#     sbatch --job-name=post_<simulation job ID> post.sh
# What it does is post_job in shell/workflow.sh, so this copy only needs replacing when
# its #SBATCH lines change.
source params.conf
source "$SETUP_PATH"
source "$WORKFLOW_PATH"

load_modules
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK NUMEXPR_MAX_THREADS=$SLURM_CPUS_PER_TASK

post_job
