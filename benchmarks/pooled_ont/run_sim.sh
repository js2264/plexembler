#!/bin/bash
# The whole genomes of S. cerevisiae and S. pombe (simulate_full.py's folder), their nanopore
# reads pooled: S. cerevisiae at 75x and S. pombe at 25x, three-fold apart, 1 % of the reads
# chimeras of the two; assembled together, binned with the pooled Hi-C, split and scaffolded by
# bin, beside each species' own reads assembled and scaffolded apart.
#
#   run_sim.sh <simulation folder> <run folder>
#
# ASSEMBLERS, run_mix.sh's list, chooses the meta-assemblers (all three by default).
set -euo pipefail
# Both folders absolute: run_mix.sh works from within the run folder.
data=$(cd "$1" && pwd)
mkdir -p "$2"
run=$(cd "$2" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
ENVS=${ENVS:-/home/user/work/envs}
export PATH=$ENVS/hic/bin:$ENVS/asm/bin:$PATH
refs=("Scer=$data/references/Scer.fa" "Spom=$data/references/Spom.fa")
size() { awk '!/^>/ {n += length($0)} END {print n}' "$1"; }
[ -s "$run/mix/mix.tsv" ] || python3 -I "$HERE/mix_reads.py" --out "$run/mix" --origin badread --seed 1 \
    --species "Scer=$data/ont/Scer.fastq.gz" --species "Spom=$data/ont/Spom.fastq.gz" \
    --depth Scer=75 --depth Spom=25 --genome-size "Scer=$(size "$data/references/Scer.fa")" \
    --genome-size "Spom=$(size "$data/references/Spom.fa")" --chimeras 0.01
bash "$HERE/run_mix.sh" "$run" --nano-hq DpnII "$data/pool/hic_R1.fastq.gz" "$data/pool/hic_R2.fastq.gz" \
    "${ASSEMBLERS:-metaflye,myloasm,metamdbg}" "${refs[@]}"
[ -s "$run/split/reads.tsv" ] || python3 -I "$HERE/pooled_ont.py" split --assembly "$run/asm/metaflye/assembly.fasta" \
    --reads "$run/eval/metaflye/reads.tsv.gz" --pool "$run/mix/pool.fastq.gz" \
    --binning "$run/binning_metaflye/tables/binning.txt" --reference "${refs[0]}" --reference "${refs[1]}" \
    --out "$run/split"
bash "$HERE/scaffold_mix.sh" "$run" metaflye DpnII GATC "$data/pool/hic_R1.fastq.gz" "$data/pool/hic_R2.fastq.gz" \
    "${refs[@]}"
echo "$(date +%T) $run done"
