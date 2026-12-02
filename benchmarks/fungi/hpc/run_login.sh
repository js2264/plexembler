#!/bin/bash
# Compute nodes without the internet (NODES_ONLINE=0): on the login node, in tmux or
# screen, the pools one after the other. Each pool's reads are downloaded here and
# prepared in a SLURM job; Nextflow runs here and sends its tasks to SLURM, but runs
# the steps that download here (offline.config). Run setup.sh first: with its
# resources, the nodes need no network.
#     tmux new -s fungi
#     bash benchmarks/fungi/hpc/run_login.sh h-01 w-01 ...      (a second tmux window: other pools)
set -euo pipefail
source "$(cd "$(dirname "$0")" && pwd)/common.sh"
[ $# -ge 1 ] || { sed -n '2,8p' "$0"; exit 1; }
[ "$NODES_ONLINE" = 0 ] || echo "NODES_ONLINE=1 in hpc.env: submit.sh runs pools in SLURM jobs, several at once"
mkdir -p "$DATA/logs"
for pool in "$@"; do
    [ -d "$FUNGI/pools/$pool" ] || { echo "$pool: no such pool (pools.tsv)"; exit 1; }
    dir="$DATA/$pool"
    if [ ! -f "$dir/provenance.tsv" ]; then
        run python3 -I "$FUNGI/scripts/fetch.py" "$pool" "$DATA"
        # Preparing is an hour of gzip: a SLURM job, not the login node's CPU.
        run srun --partition "$PARTITION" ${ACCOUNT:+--account "$ACCOUNT"} ${QOS:+--qos "$QOS"} \
            --cpus-per-task 1 --mem 4G --time 6:00:00 --job-name "prepare-$pool" \
            python3 -I "$FUNGI/scripts/prepare.py" "$pool" "$DATA"
        run rm -rf "$dir/raw"
    fi
    if nextflow_pool "$pool"; then
        clean_pool "$pool"
        echo "$(date '+%F %T') $pool: done, $dir/results"
    else
        echo "$(date '+%F %T') $pool: stopped; run this script again for it to resume"
    fi
done
