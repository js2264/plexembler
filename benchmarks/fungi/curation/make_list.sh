#!/bin/bash
# The curated list again, from scratch, in <here>/../work: ENA's runs and NCBI's
# taxonomy and assemblies of the day, the same rules. About 2 hours, most of it
# the reads' probes and the paper searches; needs Python 3 with pandas and requests,
# and a virtualenv with mappy for the Hi-C mapping check (validate_hic.py).
#     bash make_list.sh
# The runs set aside by hand (their reads checked) are blacklist.tsv's; the papers
# found by web search, ../work/manual_papers.tsv (study, id, note), if kept.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=$here/../work
mkdir -p "$work/ncbi" "$work/busco"
cp -n "$here/blacklist.tsv" "$work/blacklist.tsv"
python3 "$here/harvest_ena.py" "$work"
cd "$work/ncbi"
curl -s --fail -o assembly_summary_fungi.txt https://ftp.ncbi.nlm.nih.gov/genomes/genbank/fungi/assembly_summary.txt
curl -s --fail -o new_taxdump.tar.gz https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz
tar -xzf new_taxdump.tar.gz rankedlineage.dmp nodes.dmp merged.dmp names.dmp
grep -P '\t\|\tFungi\t\|' rankedlineage.dmp | sed 's/\t|\t/\t/g; s/\t|$//' > fungi_rankedlineage.tsv
cut -f1 fungi_rankedlineage.tsv > fungi_taxids.txt
awk -F'\t\\|\t' 'NR==FNR{ok[$1]=1; next} ($1 in ok){print $1"\t"$2"\t"$3"\t"$7"\t"$8}' fungi_taxids.txt nodes.dmp > fungi_nodes.tsv
awk -F'\t\\|\t' 'NR==FNR{ok[$1]=1; next} ($1 in ok) && $4 ~ /scientific name/ {print $1"\t"$2}' fungi_taxids.txt names.dmp > fungi_names.tsv
rm -f rankedlineage.dmp nodes.dmp names.dmp new_taxdump.tar.gz
cd "$work/busco"
curl -s --fail -O https://busco-data.ezlab.org/v6/data/information/lineages_list_odb12.2026-05-26.txt.tar.gz
tar -xzf lineages_list_odb12.2026-05-26.txt.tar.gz
cd "$here"
python3 - <<'PY'
import sys; sys.path.insert(0, ".")
import load
for kind, f in [("ont", load.ont_runs), ("hic", load.hic_runs), ("wgs", load.wgs_runs), ("rna", load.rna_runs)]:
    load.add_species(f()).to_pickle(load.WORK / f"{kind}.pkl")
PY
python3 facts.py
python3 select_runs.py   # the broad selection, kept as *_broad.pkl
python3 curate.py        # groups A and B
for i in 1 2 3 4 5; do   # runs whose metadata gives them away, then a new choice
    python3 probe.py meta
    python3 scan.py | tee /dev/stderr | grep -q "^0 added" && break
    python3 curate.py
done
python3 probe.py ont hic
python3 chromosomes.py
python3 papers.py && python3 rank_papers.py
python3 papers_extra.py && python3 papers_seq.py && python3 rank_papers.py
# The web search's findings, if kept (../work/paper_batch_*_results.tsv: study, status, doi,
# pmid, citation, evidence), then the ranking again.
python3 integrate_manual.py && python3 rank_papers.py || true
python3 build.py && python3 write_outputs.py && python3 write_docs.py
echo "Hi-C runs without a clear ligation junction: check them with validate_hic.py (mappy) before trusting their enzymes"
