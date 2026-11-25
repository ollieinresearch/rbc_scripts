#!/bin/bash
# Prepare a benchmark folder for "python -m rbc.bench": params.conf (physics, outputs,
# paths) and bench.conf (what to benchmark), each copied from the templates only if it is
# not there yet. No run scripts: rbc.bench submits shell/bench_one.sh itself.

script_path=$SCRATCH/rbc_scripts/shell

for f in params.conf bench.conf; do
    if [ -f "$PWD/$f" ]; then
        echo "kept the existing $f"
    else
        cp "$script_path/$f" .
        echo "copied $f from $script_path"
    fi
done

echo "Next: edit params.conf (RA, PR, DT, ...) and bench.conf (RES_FLOOR, ...), then"
echo "  python -m rbc.bench plan    # what would be submitted"
echo "  python -m rbc.bench         # submit the next stage"
