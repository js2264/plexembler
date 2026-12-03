# Sourced by fungi/hpc's scripts: hpc.env, and one pool's steps.
HPC=${FUNGI_HPC:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
FUNGI=$(dirname "$HPC")
# shellcheck source=hpc.env
source "$HPC/hpc.env"

run() {  # a command, or with DRY_RUN=1 the command printed
    if [ -n "${DRY_RUN:-}" ]; then echo "+ $*"; else "$@"; fi
}

prepare_pool() {  # pool: its reads downloaded and prepared, unless they are
    local pool=$1 dir="$DATA/$1"
    if [ -f "$dir/provenance.tsv" ]; then
        echo "$pool: prepared already ($dir/provenance.tsv)"
        return
    fi
    run python3 -I "$FUNGI/scripts/fetch.py" "$pool" "$DATA"
    run python3 -I "$FUNGI/scripts/prepare.py" "$pool" "$DATA"
    run rm -rf "$dir/raw"
}

nextflow_pool() {  # pool [more nextflow options]: plexembler on it, from its folder
    local pool=$1 dir="$DATA/$1"
    shift
    local args=(run "$PLEXEMBLER" -profile "$PROFILE" -c "$HPC/site.config" -c "$FUNGI/pools/$pool/pool.config"
                -params-file params.yaml -resume)
    [ -n "$REVISION" ] && args+=(-r "$REVISION")
    [ "$NODES_ONLINE" = 0 ] && args+=(-c "$HPC/offline.config")
    [ -d "$RESOURCES/busco_downloads/lineages" ] && args+=(--busco_db "$RESOURCES/busco_downloads")
    if [ -f "$RESOURCES/sourmash/ncbi-euks-fungi-2025.01.dna.k=51.sig.zip" ]; then
        args+=(--sourmash_db "$RESOURCES/sourmash/ncbi-euks-fungi-2025.01.dna.k=51.sig.zip"
               --sourmash_taxonomy "$RESOURCES/sourmash/ncbi-eukaryotes.2025.01.lineages.csv")
    fi
    [ -f "$RESOURCES/orthodb/Fungi.fa.gz" ] && args+=(--orthodb_proteins "$RESOURCES/orthodb/Fungi.fa.gz")
    (cd "$dir" 2>/dev/null || [ -n "${DRY_RUN:-}" ]; run "$NXF" "${args[@]}" "$@")
}

clean_pool() {  # pool: after a successful run, its work folder and reads, as hpc.env says
    local dir="$DATA/$1"
    [ "$KEEP_WORK" = 1 ] || run rm -rf "$dir/work"
    [ "$KEEP_READS" = 1 ] || run rm -rf "$dir/ont" "$dir"/*_R1.fastq.gz "$dir"/*_R2.fastq.gz
}
