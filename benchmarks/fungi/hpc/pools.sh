#!/bin/bash
# The pools of a tier, in the order to run them (pools.tsv's):
#     bash benchmarks/fungi/hpc/pools.sh pilot    h-01 and w-01: a small Hi-C pool and a small WGS one
#     bash benchmarks/fungi/hpc/pools.sh hic      the 7 main Hi-C pools
#     bash benchmarks/fungi/hpc/pools.sh wgsrna   the 16 main pools with WGS and RNA-seq
#     bash benchmarks/fungi/hpc/pools.sh wgs      the 66 main pools with WGS only
#     bash benchmarks/fungi/hpc/pools.sh big      genomes over 100 Mb (5 pools)
#     bash benchmarks/fungi/hpc/pools.sh host     reads likely holding a host's DNA (5 pools)
#     bash benchmarks/fungi/hpc/pools.sh all      every pool
set -euo pipefail
tsv="$(cd "$(dirname "$0")/.." && pwd)/pools.tsv"
case "${1:-}" in
    pilot)  echo h-01 w-01 ;;
    hic)    awk -F'\t' 'NR > 1 && $2 == "main" && $3 ~ /Hi-C/ { print $1 }' "$tsv" ;;
    wgsrna) awk -F'\t' 'NR > 1 && $2 == "main" && $3 == "WGS+RNA-seq" { print $1 }' "$tsv" ;;
    wgs)    awk -F'\t' 'NR > 1 && $2 == "main" && $3 == "WGS" { print $1 }' "$tsv" ;;
    big)    awk -F'\t' 'NR > 1 && $2 == "big" { print $1 }' "$tsv" ;;
    host)   awk -F'\t' 'NR > 1 && $2 == "host" { print $1 }' "$tsv" ;;
    all)    awk -F'\t' 'NR > 1 { print $1 }' "$tsv" ;;
    *)      sed -n '2,9p' "$0"; exit 1 ;;
esac
