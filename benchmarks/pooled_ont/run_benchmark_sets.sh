#!/bin/bash
# The benchmark's three sets (benchmark-data-v5), each pooled two ways with a three-fold range of
# depths, from the set's own depth down: A, S. cerevisiae the most and N. glabratus the least; B,
# the other way round. S. paradoxus, S. cerevisiae's sister species, is in the middle in both.
#
#   run_benchmark_sets.sh <sets folder> <runs folder> [set-mix ...]
set -euo pipefail
# Both folders absolute: run_mix.sh works from within the run folder.
sets=$(cd "$1" && pwd)
mkdir -p "$2"
runs=$(cd "$2" && pwd)
shift 2
HERE=$(cd "$(dirname "$0")" && pwd)
export PATH=${ENVS:-/home/user/work/envs}/asm/bin:$PATH
declare -A DEPTH=([easy]=50 [medium]=40 [hard]=30)
declare -A SHARE_A=([Scer]=1 [Spar]=0.6 [Cgla]=0.333)
declare -A SHARE_B=([Scer]=0.333 [Spar]=0.6 [Cgla]=1)
todo=("$@")
[ ${#todo[@]} -gt 0 ] || todo=(easy-A easy-B medium-A medium-B hard-A hard-B)
for item in "${todo[@]}"; do
    set_name=${item%-*} mix=${item#*-}
    data=$sets/$set_name run=$runs/$item
    args=()
    for s in Scer Spar Cgla; do
        size=$(awk -F, -v s=$s '$1 == s {print $5}' "$data/species.csv")
        if [ "$mix" = A ]; then share=${SHARE_A[$s]}; else share=${SHARE_B[$s]}; fi
        depth=$(echo "${DEPTH[$set_name]} * $share" | bc -l)
        args+=(--species "$s=$data/ont/$s.fastq.gz" --depth "$s=$depth" --genome-size "$s=$size")
    done
    [ -s "$run/mix/mix.tsv" ] || python3 -I "$HERE/mix_reads.py" --out "$run/mix" --origin badread --seed 1 "${args[@]}"
    refs=("Scer=$data/references/Scer.fa" "Spar=$data/references/Spar.fa" "Cgla=$data/references/Cgla.fa")
    bash "$HERE/run_mix.sh" "$run" --nano-hq DpnII,HinfI "$data/pool/hic_R1.fastq.gz" "$data/pool/hic_R2.fastq.gz" \
        metaflye,flye,myloasm,metamdbg "${refs[@]}"
    # metaFlye's bins scaffolded, beside each species' own assembly.
    bash "$HERE/scaffold_mix.sh" "$run" metaflye DpnII,HinfI GATC,GANTC "$data/pool/hic_R1.fastq.gz" \
        "$data/pool/hic_R2.fastq.gz" "${refs[@]}"
done
