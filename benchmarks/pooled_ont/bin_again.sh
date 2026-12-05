#!/bin/bash
# One meta-assembly of a run (run_mix.sh's) binned again from other Hi-C pairs, and its bins and
# split evaluated against the truth, without QUAST: for the real pool, its Hi-C as its two
# libraries were made, apart, no pair between the species (run_real.sh bins it with 2 % of them).
#
#   bin_again.sh <run> <assembler> <label> <enzymes> <hic R1> <hic R2>
set -euo pipefail
run=$1 assembler=$2 label=$3 enzymes=$4 hic1=$5 hic2=$6
ENVS=${ENVS:-/home/user/work/envs}
HERE=$(cd "$(dirname "$0")" && pwd)
THREADS=${THREADS:-4}
export PATH=$ENVS/hic/bin:$ENVS/asm/bin:$PATH
cd "$run"
asm=asm/$assembler/assembly.fasta
[ -s hic_$label/pool.metacool ] || hicstuff pipeline -g $asm -e $enzymes -a bwa -m 5spm -M metacool -D \
    -t $THREADS -o hic_$label -P pool -F "$hic1" "$hic2" > logs/hicstuff_$label.log 2>&1
[ -s binning_$label/tables/binning.txt ] || metator pipeline hic_$label/pool.metacool -a $asm -e $enzymes \
    -o binning_$label -t $THREADS --seed 1 -F > logs/metator_$label.log 2>&1
python3 -I "$HERE/pooled_ont.py" evaluate --assembly $asm --reads eval/$assembler/reads.tsv.gz \
    --origin mix/origin.tsv.gz --binning binning_$label/tables/binning.txt --out eval/$label > eval/$label.txt
echo "$(date +%T) $run $label done"
