#!/bin/bash
# One mix's scaffolds (run_mix.sh's run): each bin of a meta-assembly scaffolded by YaHS with the
# Hi-C pairs of its contigs, and, beside it, each species' own assembly scaffolded the same way
# from the same pooled Hi-C, mapped to the species' assemblies together (plexembler's route).
#
#   scaffold_mix.sh <run> <assembler> <enzymes> <sites> <hic R1> <hic R2> SPECIES=REFERENCE...
#
#   <enzymes>   hicstuff's: DpnII or DpnII,HinfI
#   <sites>     YaHS's: GATC or GATC,GANTC
set -euo pipefail
run=$1 assembler=$2 enzymes=$3 sites=$4 hic1=$5 hic2=$6
shift 6
ENVS=${ENVS:-/home/user/work/envs}
HERE=$(cd "$(dirname "$0")" && pwd)
THREADS=${THREADS:-4}
export PATH=$ENVS/hic/bin:$ENVS/asm/bin:$PATH
cd "$run"
ref_args=() species=()
for pair in "$@"; do
    ref_args+=(--reference "$pair")
    species+=("${pair%%=*}")
done
# The bins.
[ -s scaffold_$assembler/scaffolds.tsv ] || python3 -I "$HERE/pooled_ont.py" scaffold \
    --assembly asm/$assembler/assembly.fasta --pairs hic_$assembler/pool.valid_idx_pcrfree.pairs.gz \
    --binning binning_$assembler/tables/binning.txt "${ref_args[@]}" --enzymes "$sites" \
    --quast "$ENVS/qc/bin/quast.py" --threads $THREADS --out scaffold_$assembler > scaffold_$assembler.txt
# The species' own assemblies, their contigs named <species>__<contig>, and their Hi-C map.
if [ ! -s asm/own_all.fasta ]; then
    for s in "${species[@]}"; do
        sed "s/^>/>${s}__/" asm/own_$s/assembly.fasta
    done > asm/own_all.fasta
fi
[ -s hic_own/pool.valid_idx_pcrfree.pairs.gz ] || hicstuff pipeline -g asm/own_all.fasta -e $enzymes -a bwa \
    -m 5spm -M metacool -D -t $THREADS -o hic_own -P pool -F "$hic1" "$hic2" > logs/hicstuff_own.log 2>&1
[ -s scaffold_own/scaffolds.tsv ] || python3 -I "$HERE/pooled_ont.py" scaffold --assembly asm/own_all.fasta \
    --pairs hic_own/pool.valid_idx_pcrfree.pairs.gz "${ref_args[@]}" --enzymes "$sites" \
    --quast "$ENVS/qc/bin/quast.py" --threads $THREADS --out scaffold_own > scaffold_own.txt
echo "$(date +%T) $run scaffolds done"
