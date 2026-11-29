#!/bin/bash
# The real pool's reads (S. pombe 972 h-, S. cerevisiae S288C) and their references, from ENA
# and NCBI, into ./raw and ./refs; then prepare.py writes ./pool (docs/real-runs.md). Run it in
# the folder the data go in, an empty one: bash <checkout>/benchmarks/real_pool/download.sh
# A large file's first bytes only: 8 ranged requests at once, each completed until whole (a part
# can end early through a proxy); curl --fail, so an HTTP error's page is never appended to a
# part, and a part that stalls for a minute is cut and resumed. aria2c, which cannot stop at a
# byte, fetches whole files. About 10 GB, 20 to 25 min at 8 MB/s; delete ./raw once ./pool is
# written and its provenance.tsv reads right.
set -euo pipefail
mkdir -p raw refs
E=https://ftp.sra.ebi.ac.uk/vol1/fastq

range_get() {  # URL BYTES OUT
    local url=$1 bytes=$2 out=$3 parts=8 i
    local size=$(( (bytes + parts - 1) / parts ))
    for i in $(seq 0 $((parts - 1))); do
        (
            start=$(( i * size )); end=$(( start + size - 1 ))
            [ "$end" -ge "$bytes" ] && end=$(( bytes - 1 ))
            want=$(( end - start + 1 )); : > "$out.part$i"
            for try in $(seq 1 20); do
                got=$(stat -c %s "$out.part$i")
                [ "$got" -ge "$want" ] && break
                curl -s --fail --speed-limit 1000 --speed-time 60 \
                    -r "$(( start + got ))-$end" "$url" >> "$out.part$i" || sleep 5
            done
        ) &
    done
    wait
    cat $(for i in $(seq 0 $((parts - 1))); do echo "$out.part$i"; done) > "$out"
    rm -f "$out".part*
    [ "$(stat -c %s "$out")" -eq "$bytes" ] || { echo "$out: short download"; exit 1; }
    echo "$(date +%T) $out: $bytes bytes"
}

range_get $E/SRR373/036/SRR37366436/SRR37366436_1.fastq.gz 1350000000 raw/Spom_ont.part.gz
range_get $E/SRR373/047/SRR37344447/SRR37344447_1.fastq.gz 1150000000 raw/Scer_ont.part.gz
range_get $E/SRR126/083/SRR12692583/SRR12692583_1.fastq.gz 600000000 raw/Spom_hic_1.part.gz
range_get $E/SRR126/083/SRR12692583/SRR12692583_2.fastq.gz 640000000 raw/Spom_hic_2.part.gz
range_get $E/SRR507/001/SRR5077811/SRR5077811_1.fastq.gz 620000000 raw/Scer_hic_1.part.gz
range_get $E/SRR507/001/SRR5077811/SRR5077811_2.fastq.gz 620000000 raw/Scer_hic_2.part.gz
range_get $E/SRR136/073/SRR13602373/SRR13602373_1.fastq.gz 520000000 raw/Spom_wgs_1.part.gz
range_get $E/SRR136/073/SRR13602373/SRR13602373_2.fastq.gz 520000000 raw/Spom_wgs_2.part.gz
for acc in SRR35259339:SRR352/039 SRR35259338:SRR352/038 SRR20139750:SRR201/050 SRR20139749:SRR201/049; do
    run=${acc%%:*}; dir=${acc##*:}
    for mate in 1 2; do
        range_get $E/$dir/$run/${run}_$mate.fastq.gz 350000000 raw/${run}_$mate.part.gz
    done
done

# S. cerevisiae's WGS whole (1.25 GB), checked against ENA's md5; the references, their CDS,
# their assembly reports (their chromosomes' names) and their annotations (the centromeres).
aria2c -q -Z -x 16 -s 16 -m 10 --retry-wait 5 -d raw \
    $E/SRR373/080/SRR37344480/SRR37344480_1.fastq.gz $E/SRR373/080/SRR37344480/SRR37344480_2.fastq.gz
md5=$(curl -s --fail "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR37344480&result=read_run&fields=fastq_md5&format=tsv" | tail -1 | cut -f2)
for mate in 1 2; do
    [ "$(md5sum raw/SRR37344480_$mate.fastq.gz | cut -d' ' -f1)" = "$(echo "$md5" | cut -d';' -f$mate)" ] \
        || { echo "raw/SRR37344480_$mate.fastq.gz: not ENA's md5"; exit 1; }
done
echo "$(date +%T) raw/SRR37344480: ENA's md5"
N=https://ftp.ncbi.nlm.nih.gov/genomes/all
for a in GCF/000/002/945/GCF_000002945.2_ASM294v3 GCF/000/146/045/GCF_000146045.2_R64; do
    name=$(basename $a)
    aria2c -q -Z -x 4 -s 4 -m 10 --retry-wait 5 -d refs "$N/$a/${name}_genomic.fna.gz" \
        "$N/$a/${name}_cds_from_genomic.fna.gz" "$N/$a/${name}_assembly_report.txt" \
        "$N/$a/${name}_genomic.gff.gz"
done
echo "$(date +%T) refs"
python3 -I "$(dirname "$0")/prepare.py" "$PWD"
echo done
