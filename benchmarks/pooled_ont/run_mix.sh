#!/bin/bash
# One mix of pooled nanopore reads (mix_reads.py's folder, <run>/mix), from the meta-assemblies to
# the bins and their evaluation, beside each species assembled from its own reads:
#
#   run_mix.sh <run> <flye mode> <enzymes> <hic R1> <hic R2> <assemblers> SPECIES=REFERENCE...
#
#   <flye mode>    --nano-hq (R10 reads) or --nano-raw (R9, or a mix of both)
#   <enzymes>      the Hi-C library's, as hicstuff and metaTOR take them: DpnII,HinfI
#   <assemblers>   comma-separated, of metaflye (flye --meta), flye (flye on the pool, as on one
#                  species), myloasm, metamdbg (R10 reads only)
#
# Every step is skipped when its output is there. Tools from PATH (ENVS, below): flye, myloasm,
# metaMDBG, minimap2, pigz (asm), hicstuff and metator (hic), quast.py (qc).
set -euo pipefail
run=$1 mode=$2 enzymes=$3 hic1=$4 hic2=$5 assemblers=$6
shift 6
ENVS=${ENVS:-/home/user/work/envs}
HERE=$(cd "$(dirname "$0")" && pwd)
THREADS=${THREADS:-4}
export PATH=$ENVS/hic/bin:$ENVS/asm/bin:$PATH
cd "$run"
mkdir -p asm logs eval
declare -A refs
species=()
for pair in "$@"; do
    species+=("${pair%%=*}")
    refs[${pair%%=*}]=${pair#*=}
done
tree_rss() {  # PID: the resident memory of the process and of all its descendants, in kB
    ps -eo pid=,ppid=,rss= | awk -v root="$1" '{up[$1] = $2; rss[$1] = $3}
        END {for (p in up) {q = p; while (q != root && (q in up) && q > 1) q = up[q]; if (q == root) s += rss[p]}
             print s + 0}'
}
timed() {  # NAME COMMAND...: the command's wall time and peak memory, in logs/times.tsv
    local name=$1; shift
    local start=$(date +%s)
    "$@" > "logs/$name.log" 2>&1 &
    local pid=$! peak=0 rss
    while kill -0 $pid 2>/dev/null; do
        rss=$(tree_rss $pid)
        [ "$rss" -gt "$peak" ] && peak=$rss
        sleep 2
    done
    wait $pid && status=0 || status=$?
    printf "%s\t%d\t%.2f\t%d\n" "$name" $(( $(date +%s) - start )) "$(echo "$peak / 1048576" | bc -l)" $status >> logs/times.tsv
    return $status
}

# The meta-assemblies.
for a in ${assemblers//,/ }; do
    out=asm/$a/assembly.fasta
    [ -s "$out" ] && continue
    case $a in
        metaflye) timed metaflye flye --meta $mode mix/pool.fastq.gz -o asm/metaflye -t $THREADS ;;
        flye) timed flye_pool flye $mode mix/pool.fastq.gz --no-alt-contigs -o asm/flye -t $THREADS ;;
        myloasm)
            timed myloasm myloasm mix/pool.fastq.gz -o asm/myloasm_out -t $THREADS --clean-dir
            mkdir -p asm/myloasm && cp asm/myloasm_out/assembly_primary.fa $out ;;
        metamdbg)
            timed metamdbg metaMDBG asm --out-dir asm/metamdbg_out --in-ont mix/pool.fastq.gz --threads $THREADS
            mkdir -p asm/metamdbg && zcat asm/metamdbg_out/contigs.fasta.gz > $out ;;
    esac
done

# Each species from its own reads: the route plexembler takes today.
for s in "${species[@]}"; do
    [ -s asm/own_$s/assembly.fasta ] && continue
    timed own_$s flye $mode mix/species/$s.fastq.gz --no-alt-contigs -o asm/own_$s -t $THREADS || true
done

# Each meta-assembly's contact map and bins, and its evaluation.
ref_args=() base_args=()
for s in "${species[@]}"; do
    ref_args+=(--reference "$s=${refs[$s]}")
    [ -s asm/own_$s/assembly.fasta ] && base_args+=(--baseline "$s=asm/own_$s/assembly.fasta")
done
for a in ${assemblers//,/ }; do
    asm=asm/$a/assembly.fasta
    [ -s "$asm" ] || { echo "$a: no assembly"; continue; }
    if [ ! -s hic_$a/pool.metacool ]; then
        timed hicstuff_$a hicstuff pipeline -g $asm -e $enzymes -a bwa -m 5spm -M metacool -D \
            -t $THREADS -o hic_$a -P pool -F "$hic1" "$hic2"
    fi
    if [ ! -s binning_$a/tables/binning.txt ]; then
        timed metator_$a metator pipeline hic_$a/pool.metacool -a $asm -e $enzymes -o binning_$a \
            -t $THREADS --seed 1 -F
    fi
    [ -s eval/$a/reads.tsv.gz ] || python3 -I "$HERE/pooled_ont.py" assign --assembly $asm \
        --reads mix/pool.fastq.gz --out eval/$a/reads.tsv.gz --threads $THREADS
    [ -s eval/$a/summary.json ] || python3 -I "$HERE/pooled_ont.py" evaluate --assembly $asm \
        --reads eval/$a/reads.tsv.gz --origin mix/origin.tsv.gz \
        --binning binning_$a/tables/binning.txt "${ref_args[@]}" "${base_args[@]}" \
        --quast "$ENVS/qc/bin/quast.py" --threads $THREADS --out eval/$a > eval/$a.txt
    # The contigs metaTOR left unbinned (its bins under 500 kb: a mitochondrion's), given to the
    # species whose bins their Hi-C pairs touch most, and the bins and split evaluated again.
    [ -s contacts_$a/binning.txt ] || python3 -I "$HERE/pooled_ont.py" contacts --assembly $asm \
        --pairs hic_$a/pool.valid_idx_pcrfree.pairs.gz --binning binning_$a/tables/binning.txt \
        "${ref_args[@]}" --threads $THREADS --out contacts_$a > logs/contacts_$a.log
    [ -s eval/${a}_attached/summary.json ] || python3 -I "$HERE/pooled_ont.py" evaluate --assembly $asm \
        --reads eval/$a/reads.tsv.gz --origin mix/origin.tsv.gz --binning contacts_$a/binning.txt \
        "${ref_args[@]}" --threads $THREADS --out eval/${a}_attached > eval/${a}_attached.txt
done
echo "$(date +%T) $run done"
