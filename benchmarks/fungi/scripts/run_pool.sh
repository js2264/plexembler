#!/bin/bash
# One pool, from ENA to plexembler's results: its reads downloaded (fetch.py) and
# prepared (prepare.py) into <data>/<pool>/, then the pipeline run there.
#
#     bash run_pool.sh <pool> <data folder> [more nextflow options, e.g. -resume -c site.config]
#
# Environment, all optional:
#   PLEXEMBLER     the pipeline: a checkout's path, or js2264/plexembler (the default)
#   PROFILE        the profile (default docker): apptainer, singularity, micromamba, ...
#   ORTHODB_FUNGI  OrthoDB's proteins of the fungi (Fungi.fa.gz): every species through BRAKER3
#   NXF            the nextflow command (default nextflow; or: plexembler run)
#   SKIP_FETCH=1   the reads are downloaded and prepared already
set -euo pipefail
[ $# -ge 2 ] || { sed -n '2,15p' "$0"; exit 1; }
pool=$1; data=$2; shift 2
here=$(cd "$(dirname "$0")/.." && pwd)
data=$(mkdir -p "$data" && cd "$data" && pwd)
if [ -z "${SKIP_FETCH:-}" ]; then
    python3 -I "$here/scripts/fetch.py" "$pool" "$data"
    python3 -I "$here/scripts/prepare.py" "$pool" "$data"
fi
cd "$data/$pool"
set -x
${NXF:-nextflow} run "${PLEXEMBLER:-js2264/plexembler}" -profile "${PROFILE:-docker}" \
    -c "$here/pools/$pool/pool.config" -params-file params.yaml \
    ${ORTHODB_FUNGI:+--orthodb_proteins "$ORTHODB_FUNGI"} "$@"
