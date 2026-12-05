#!/bin/bash
# The real pool (docs/real-runs.md) with its nanopore reads pooled: S. pombe's R9.4.1 reads at
# 75x and S. cerevisiae's R10.4.1 reads at 25x, three-fold apart, assembled together, binned with
# the pooled Hi-C, and split by bin for plexembler. In the folder download.sh filled (raw/, refs/):
#
#   run_real.sh <data folder> <run folder>
#
# The two species' runs and Hi-C libraries were made apart, so the pool is given what one library
# of the pooled DNA, and of the pooled cells, would hold: 1 % of its nanopore reads chimeras of
# the two species (mix_reads.py --chimeras), 2 % of its Hi-C pairs between them (mix_hic.py).
set -euo pipefail
# Both folders absolute: run_mix.sh works from within the run folder.
data=$(cd "$1" && pwd)
mkdir -p "$2"
run=$(cd "$2" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
ENVS=${ENVS:-/home/user/work/envs}
export PATH=$ENVS/hic/bin:$ENVS/asm/bin:$PATH
# The pool: each species' nanopore reads, the pooled Hi-C, WGS and RNA-seq (real_pool/prepare.py).
[ -s "$data/pool/provenance.tsv" ] || python3 -I "$HERE/../real_pool/prepare.py" "$data"
# The references, plain.
for pair in Scer:GCF_000146045.2_R64 Spom:GCF_000002945.2_ASM294v3; do
    [ -s "$data/refs/${pair%%:*}.fa" ] || zcat "$data/refs/${pair#*:}_genomic.fna.gz" > "$data/refs/${pair%%:*}.fa"
done
refs=("Scer=$data/refs/Scer.fa" "Spom=$data/refs/Spom.fa")
# The pooled run: chopper's filters by chemistry, then each species drawn to its depth.
[ -s "$run/mix/mix.tsv" ] || python3 -I "$HERE/mix_reads.py" --out "$run/mix" --seed 1 \
    --species "Spom=$data/pool/ont/Spom.fastq.gz" --species "Scer=$data/pool/ont/Scer.fastq.gz" \
    --chemistry Spom=r9 --chemistry Scer=r10 --depth Spom=75 --depth Scer=25 \
    --genome-size Spom=12600000 --genome-size Scer=12100000 --chimeras 0.01
# The pooled Hi-C, 2 % of its pairs between the two species.
[ -s "$run/hic_mixed/mix_hic.tsv" ] || python3 -I "$HERE/mix_hic.py" --r1 "$data/pool/hic_R1.fastq.gz" \
    --r2 "$data/pool/hic_R2.fastq.gz" --species Spom=SRR12692583 --species Scer=SRR5077811 --share 0.02 \
    --out "$run/hic_mixed"
# Flye's raw mode: the pool holds R9.4.1 reads.
bash "$HERE/run_mix.sh" "$run" --nano-raw DpnII "$run/hic_mixed/hic_R1.fastq.gz" "$run/hic_mixed/hic_R2.fastq.gz" \
    metaflye "${refs[@]}"
# Each bin's reads, the bin named after the reference its contigs align to most, with the contigs
# metaTOR left out that their Hi-C pairs gave a species (run_mix.sh's contacts step): the reads
# plexembler's pooled run takes (run_plexembler.sh).
[ -s "$run/split/reads.tsv" ] || python3 -I "$HERE/pooled_ont.py" split --assembly "$run/asm/metaflye/assembly.fasta" \
    --reads "$run/eval/metaflye/reads.tsv.gz" --pool "$run/mix/pool.fastq.gz" \
    --binning "$run/contacts_metaflye/binning.txt" --reference "${refs[0]}" --reference "${refs[1]}" \
    --out "$run/split"
echo "$(date +%T) $run split done"
# Each bin scaffolded with its Hi-C pairs, beside each species' own assembly.
bash "$HERE/scaffold_mix.sh" "$run" metaflye DpnII GATC "$run/hic_mixed/hic_R1.fastq.gz" \
    "$run/hic_mixed/hic_R2.fastq.gz" "${refs[@]}"
echo "$(date +%T) $run done"
