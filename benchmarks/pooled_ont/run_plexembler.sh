#!/bin/bash
# plexembler on the real pool from its pooled nanopore reads (run_real.sh's run): each species'
# reads are those of its bin (split/), or, for the route plexembler takes today, the species'
# own reads of the same mix (mix/species/); the pooled Hi-C, WGS and RNA-seq libraries either way.
#
#   run_plexembler.sh <data folder> <run folder> <pooled|own> [nextflow options...]
#
# The settings are the real pool's (benchmarks/real_pool/real_pool.config, --ont_max_depth 50);
# a site's config goes in the options (-c site.config). POOL names the folder of the short-read
# libraries in the data folder (pool, by default; cut_pool.py's, for a smaller disk).
set -euo pipefail
data=$(cd "$1" && pwd) run=$(cd "$2" && pwd) route=$3
shift 3
HERE=$(cd "$(dirname "$0")" && pwd)
out=$run/plexembler_$route
mkdir -p "$out"
case $route in
    pooled) reads=$run/split ;;
    own) reads=$run/mix/species ;;
    *) echo "route: pooled or own"; exit 1 ;;
esac
cat > "$out/species.csv" <<EOF
species,pool,ont,chemistry,genome_size,ploidy,n_chromosomes,busco_lineage,genetic_code,telomere_repeat
Spom,yeasts,$reads/Spom.fastq.gz,r9,12.6m,1,3,ascomycota_odb12,1,NA
Scer,yeasts,$reads/Scer.fastq.gz,r10,12.1m,1,16,saccharomycetes_odb12,1,NA
EOF
cat > "$out/params.yaml" <<EOF
input: $out/species.csv
libraries: $data/${POOL:-pool}/libraries.csv
outdir: $out/results
ont_max_depth: 50
save_split_reads: true
publish_dir_mode: link
EOF
cd "$out"
nextflow run "$HERE/../.." -profile docker -c "$HERE/../real_pool/real_pool.config" \
    -params-file "$out/params.yaml" -w "$out/work" -ansi-log false "$@"
