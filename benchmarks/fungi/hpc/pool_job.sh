#!/bin/bash
# One pool's SLURM job, submitted by submit.sh (POOL and FUNGI_HPC given): its reads
# downloaded and prepared, plexembler run on them, then cleaned up.
set -euo pipefail
source "${FUNGI_HPC:?submitted by submit.sh}/common.sh"
pool=${POOL:?submitted by submit.sh}
echo "$(date '+%F %T') $pool on $(hostname), job ${SLURM_JOB_ID:-}"
module load apptainer 2>/dev/null || module load singularity 2>/dev/null || true
prepare_pool "$pool"
nextflow_pool "$pool"
clean_pool "$pool"
echo "$(date '+%F %T') $pool: done, $DATA/$pool/results"
