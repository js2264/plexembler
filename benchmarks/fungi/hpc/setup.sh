#!/bin/bash
# Once, on a login node with the internet: what every pool's run reads, into
# $RESOURCES (hpc.env). About 6 GB, half of it BUSCO's 43 lineages. Run again, it
# fetches only what is missing.
#     bash benchmarks/fungi/hpc/setup.sh
set -euo pipefail
source "$(cd "$(dirname "$0")" && pwd)/common.sh"
engine=$(command -v apptainer || command -v singularity || true)
[ -n "$engine" ] || { echo "No apptainer or singularity here: load its module first"; exit 1; }
mkdir -p "$RESOURCES"/{images,sourmash,orthodb,medaka}
cd "$RESOURCES"

get() {  # url file: downloaded once, resumed if cut
    [ -s "$2" ] && { echo "kept $2"; return; }
    curl -L --fail --retry 5 -C - -o "$2.part" "$1" && mv "$2.part" "$2" && echo "fetched $2"
}

# sourmash's fungal database and its taxonomy (the pipeline's defaults), for
# each species' closest known genome.
S=https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/ncbi-euks-2025.01
get "$S/ncbi-euks-fungi-2025.01.dna.k=51.sig.zip" "sourmash/ncbi-euks-fungi-2025.01.dna.k=51.sig.zip"
get "$S/ncbi-eukaryotes.2025.01.lineages.csv" "sourmash/ncbi-eukaryotes.2025.01.lineages.csv"

# OrthoDB's proteins of the fungi: every species through BRAKER3, with its own model.
get https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/Fungi.fa.gz orthodb/Fungi.fa.gz

# BUSCO's lineages of every pool, with the pipeline's own BUSCO (its image is cached
# where the runs will find it).
lineages=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "busco_lineage") c = i; next }
                       $c != "" { print $c }' "$FUNGI/catalog.tsv" | sort -u)
missing=$(for l in $lineages; do [ -d "busco_downloads/lineages/$l" ] || echo "$l"; done)
if [ -n "$missing" ]; then
    "$engine" exec docker://community.wave.seqera.io/library/busco:6.1.0--c502c35c2ab05540 \
        busco --download_path "$RESOURCES/busco_downloads" --download $missing
fi
echo "BUSCO lineages: $(ls busco_downloads/lineages | wc -l) of $(echo "$lineages" | wc -w)"

# Medaka's R9.4.1 model (293 species are R9), as the yeast pool's run took it: from
# ONT's own Medaka image. Without it, Medaka downloads it from GitHub on the node.
model=medaka/r941_min_sup_g507_model_pt.tar.gz
if [ ! -s "$model" ]; then
    "$engine" exec -B "$RESOURCES/medaka:/out" docker://ontresearch/medaka:latest python - <<'PY' || true
import glob, os, shutil
import medaka
found = sorted(glob.glob(os.path.join(os.path.dirname(medaka.__file__), "data", "r941_min_sup_g507_model*")))
if found:
    shutil.copy(found[0], "/out/r941_min_sup_g507_model_pt.tar.gz")
    print("Medaka's R9.4.1 model:", os.path.basename(found[0]))
else:
    print("ONT's image holds no r941_min_sup_g507 model: Medaka will download it on the node")
PY
fi
ls -la "$model" 2>/dev/null || echo "no $model: R9 species' Medaka needs the internet on its node"
du -sh "$RESOURCES"
