"""Per-species facts for every species with nanopore runs: lineage, genetic code,
BUSCO odb12 lineage, NCBI assemblies (genome size, reference). -> work/facts.pkl"""

import re
import sys

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import load

nodes, ranked, merged = load.taxonomy()
names = (
    pd.read_csv(
        load.NCBI / "fungi_names.tsv",
        sep="\t",
        header=None,
        dtype=str,
        names=["tax_id", "name"],
    )
    .drop_duplicates("tax_id")
    .set_index("tax_id")["name"]
)

# BUSCO's fungal odb12 lineages, each mapped to an NCBI taxon by its name.
BUSCO_TREE = (load.WORK / "busco" / "lineages_list_odb12.2026-05-26.txt").read_text()
fungal = []
inside = False
for line in BUSCO_TREE.splitlines():
    m = re.match(r"^(\s*)- (\w+)_odb12", line)
    if not m:
        continue
    depth, name = len(m.group(1)), m.group(2)
    if name == "fungi":
        inside, root_depth = True, depth
        fungal.append(name)
        continue
    if inside:
        if depth <= root_depth:
            break
        fungal.append(name)
by_name = {v.lower(): k for k, v in names.items()}
# BUSCO's saccharomycetes is the subphylum's yeasts (OrthoDB's taxonomy); NCBI's class
# Saccharomycetes is narrower since the 2023 reclassification: use Saccharomycotina.
OVERRIDE = {"saccharomycetes": "147537", "fungi": "4751"}
busco_taxa = {}
for name in fungal:
    t = OVERRIDE.get(name) or by_name.get(name)
    if t is None:
        print("BUSCO lineage without NCBI taxon:", name)
        continue
    busco_taxa[t] = name
print(f"{len(busco_taxa)} fungal BUSCO lineages mapped")


def busco_lineage(tax_id):
    for t in load.ancestors(tax_id):  # deepest first
        if t in busco_taxa:
            return busco_taxa[t] + "_odb12"
    return "fungi_odb12"


asm = pd.read_csv(
    load.NCBI / "assembly_summary_fungi.txt", sep="\t", skiprows=1, dtype=str
)
asm.columns = [c.lstrip("#") for c in asm.columns]
asm = asm[asm.version_status == "latest"].copy()
for c in [
    "genome_size",
    "genome_size_ungapped",
    "replicon_count",
    "scaffold_count",
    "contig_count",
    "protein_coding_gene_count",
]:
    asm[c] = pd.to_numeric(asm[c], errors="coerce")
LEVEL = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
CAT = {"reference genome": 0, "representative genome": 1}
asm["level_rank"] = asm.assembly_level.map(LEVEL).fillna(4)
asm["cat_rank"] = asm.refseq_category.map(CAT).fillna(2)
asm["species_taxid"] = asm.species_taxid.map(lambda t: merged.get(t, t))
# Partial assemblies (an accessory chromosome, a mitochondrion, a locus) are not genomes:
# under 1 Mb, or under half the species' median.
asm = asm[asm.genome_size >= 1e6]
med = asm.groupby("species_taxid").genome_size.transform("median")
asm = asm[asm.genome_size >= 0.5 * med]
asm = asm.sort_values(
    ["species_taxid", "cat_rank", "level_rank", "scaffold_count", "seq_rel_date"],
    ascending=[True, True, True, True, False],
)
asm.to_pickle(load.WORK / "assemblies.pkl")

ont = pd.read_pickle(load.WORK / "ont.pkl")
species = sorted(set(ont.species_taxid.dropna()))
rows = []
by_sp = dict(tuple(asm.groupby("species_taxid")))
for sp in species:
    lin = load.lineage(sp)
    a = by_sp.get(sp)
    row = {
        "species_taxid": sp,
        "species": names.get(sp, lin.get("name", "")),
        "genus": lin.get("genus", ""),
        "family": lin.get("family", ""),
        "order": lin.get("order", ""),
        "class": lin.get("class", ""),
        "phylum": lin.get("phylum", ""),
        "genetic_code": load.genetic_code(sp),
        "busco_lineage": busco_lineage(sp),
        "n_assemblies": 0 if a is None else len(a),
    }
    if a is not None and len(a):
        ref = a.iloc[0]
        chrom = a[a.level_rank <= 1]
        row.update(
            {
                "ref_accession": ref.assembly_accession,
                "ref_level": ref.assembly_level,
                "ref_name": ref.asm_name,
                "ref_strain": ref.infraspecific_name,
                "ref_size": ref.genome_size,
                "ref_category": ref.refseq_category,
                "ref_pubmed": ref.pubmed_id,
                "median_size": a.genome_size.median(),
                "best_chrom_accession": chrom.iloc[0].assembly_accession
                if len(chrom)
                else "",
                "best_chrom_replicons": chrom.iloc[0].replicon_count
                if len(chrom)
                else None,
            }
        )
    rows.append(row)
facts = pd.DataFrame(rows)
# Genome size: the reference's when chromosome-level, else the median of the species' assemblies;
# without any assembly, the genus' median, flagged.
genus_med = (
    asm.assign(genus=asm.species_taxid.map(lambda t: load.lineage(t).get("genus", "")))
    .groupby("genus")
    .genome_size.median()
)
facts["genome_size"] = facts.apply(
    lambda r: (
        r.ref_size
        if r.get("ref_level") in ("Complete Genome", "Chromosome")
        else r.get("median_size")
    ),
    axis=1,
)
facts["size_source"] = facts.apply(
    lambda r: (
        "reference"
        if r.get("ref_level") in ("Complete Genome", "Chromosome")
        else ("median of assemblies" if pd.notna(r.get("median_size")) else "")
    ),
    axis=1,
)
missing = facts.genome_size.isna()
facts.loc[missing, "genome_size"] = facts.loc[missing, "genus"].map(genus_med)
facts.loc[missing & facts.genome_size.notna(), "size_source"] = "genus median"
facts.to_pickle(load.WORK / "facts.pkl")
print(facts.size_source.value_counts(dropna=False))
print(facts.busco_lineage.value_counts().head(30))
print(facts.genetic_code.value_counts())
print(
    facts[facts.genetic_code != "1"][["species", "genetic_code"]].head(20).to_string()
)
