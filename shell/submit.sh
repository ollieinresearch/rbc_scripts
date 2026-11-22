#!/bin/bash
# Run from a login node inside the run directory (any cluster):
#     bash $SCRIPTS_PATH/shell/submit.sh                      # picks the launcher for this cluster
#     bash $SCRIPTS_PATH/shell/submit.sh run_sim.sh [sbatch options]
# Queues the simulation, then the run's post.sh to start when it ends (whatever its exit
# state), named post_<simulation job ID>. Warns, without stopping, if the last post job
# held pruning (PRUNE_HOLD) or if origin.txt names another cluster.

mkdir -p jobs
set -e
if [[ -n $1 && $1 != -* ]]; then script=$1; shift
elif [[ ${CC_CLUSTER:-} == trillium ]]; then script=run_sim_trillium.sh
else script=run_sim.sh; fi
[[ -f $script ]] || { echo "no $script in $PWD (copy it from \$SCRIPTS_PATH/shell/)"; exit 1; }
source params.conf

if [[ -f PRUNE_HOLD ]]; then
    echo "WARNING: an earlier post job held pruning in this run (PRUNE_HOLD):"
    tail -n 3 PRUNE_HOLD | sed 's/^/    /'
    echo "    Submitting anyway; old checkpoints are kept until you delete PRUNE_HOLD."
fi
if [[ -s origin.txt && $(< origin.txt) != "${CC_CLUSTER:-unknown}" ]]; then
    echo "WARNING: origin.txt says this run belongs to $(< origin.txt), not ${CC_CLUSTER:-unknown}."
    echo "    Submitting anyway. If you moved the run on purpose: echo ${CC_CLUSTER:-unknown} > origin.txt"
fi
if [[ -f post.sh ]]; then
    post=$PWD/post.sh
    grep -q post_job post.sh || echo "WARNING: ./post.sh predates the housekeeping step; replace it: cp $SCRIPTS_PATH/shell/post.sh ."
else
    post=$SCRIPTS_PATH/shell/post.sh
    echo "no post.sh here; using $post"
fi

echo pending > .post_queued
jid=$(sbatch --parsable "$@" "$script")
if pid=$(sbatch --parsable --dependency=afterany:"$jid" --job-name="post_${jid}" "$post"); then
    echo "$pid" > .post_queued
    echo "simulation job $jid ($script), post-processing job $pid (starts after $jid)"
else
    rm -f .post_queued
    echo "simulation job $jid queued; post-processing NOT queued"
fi
