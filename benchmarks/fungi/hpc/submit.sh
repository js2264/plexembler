#!/bin/bash
# Compute nodes with the internet (NODES_ONLINE=1): each pool one SLURM job, at most
# $SLOTS at once. A job downloads and prepares its pool's reads, runs plexembler on
# them (its tasks SLURM jobs of their own), then cleans up as hpc.env says.
#     bash benchmarks/fungi/hpc/submit.sh hw-01 hw-02 hw-03       some pools
#     bash benchmarks/fungi/hpc/submit.sh $(bash benchmarks/fungi/hpc/pools.sh hic)   a tier (pools.sh lists them)
#     DRY_RUN=1 bash benchmarks/fungi/hpc/submit.sh h-01           the sbatch command, not run
# A job that stops (time, a failed task) is submitted again the same way: its pool
# resumes where it stopped (-resume; reads prepared already are kept).
set -euo pipefail
source "$(cd "$(dirname "$0")" && pwd)/common.sh"
[ $# -ge 1 ] || { sed -n '2,10p' "$0"; exit 1; }
[ "$NODES_ONLINE" = 1 ] || { echo "NODES_ONLINE=0 in hpc.env: run run_login.sh on the login node instead"; exit 1; }
mkdir -p "$DATA/logs"
i=0
for pool in "$@"; do
    [ -d "$FUNGI/pools/$pool" ] || { echo "$pool: no such pool (pools.tsv)"; exit 1; }
    # A slot is a job name: SLURM runs one job of a name at a time (singleton).
    slot=$(( i % SLOTS )); i=$(( i + 1 ))
    run sbatch --job-name "plexembler-slot$slot" --dependency singleton --comment "$pool" \
        --partition "$PARTITION" ${ACCOUNT:+--account "$ACCOUNT"} ${QOS:+--qos "$QOS"} \
        --cpus-per-task 2 --mem 8G --time "$HEAD_TIME" \
        --output "$DATA/logs/$pool.%j.log" \
        --export "ALL,POOL=$pool,FUNGI_HPC=$HPC" "$HPC/pool_job.sh"
done
echo "squeue -u ${USER:-$(id -un)} -o '%.10i %.18j %.12k %.8T %.10M %R' shows them; $DATA/logs/<pool>.<job>.log their logs"
