"""The deliverables, from work/catalog.pkl: fungi/catalog.tsv, runs.tsv (the
download manifest), pools.tsv, excluded.tsv, references.tsv, and each pool's
species.csv, libraries.csv, params.yaml and pool.config.
"""

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
OUT = W.parent if W.parent.name == "fungi" else W.parent / "fungi"
cat = pd.read_pickle(W / "catalog.pkl")
runs = pd.read_pickle(W / "selected_runs.pkl")
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
bl = pd.read_csv(W / "blacklist.tsv", sep="\t")
sp_papers = pd.read_pickle(W / "study_papers.pkl")
ptable = pd.read_pickle(W / "paper_table.pkl")

cat = cat.copy()
runs = runs.merge(
    cat[["species_taxid", "id", "species", "pool", "use"]], on="species_taxid"
)

# ------------------------------------------------------------------ the manifest
MB = 1 << 20
rows = []
for (sp, kind), g in runs.groupby(["species_taxid", "kind"], sort=False):
    c = cat[cat.species_taxid == sp].iloc[0]
    for rep, (_, r) in enumerate(g.iterrows(), 1):
        x = meta.loc[r.run]
        files = [f for f in str(x.fastq_ftp).split(";") if f]
        sizes = [int(b) for b in str(x.fastq_bytes).split(";") if b.isdigit()]
        md5s = str(x.fastq_md5).split(";")
        if kind == "ont":
            f1 = [(f, b, m) for f, b, m in zip(files, sizes, md5s, strict=False)]
            f1 = [t for t in f1 if not t[0].endswith("_2.fastq.gz")][:1]
            pair = f1
        else:
            pair = [
                (f, b, m)
                for f, b, m in zip(files, sizes, md5s, strict=False)
                if f.endswith(("_1.fastq.gz", "_2.fastq.gz"))
            ]
        if not pair:
            raise ValueError(f"{r.run}: no FASTQ file")
        take = float(r["take"])
        if kind == "ont":
            frac = take / x.base_count
            library = "ont"
        else:
            pairs = (
                take if r["unit"] == "pairs" else take / (x.base_count / x.read_count)
            )
            take = int(min(pairs, x.read_count))
            frac = take / x.read_count
            library = {"wgs": "wgs", "hic": "hic", "rna": f"rna-{rep}"}[kind]
        fetch = []
        for _f, b, _m in pair:
            want = int(min(b, frac * b * 1.15 + 8 * MB))
            fetch.append(b if want >= 0.95 * b else want)
        rows.append(
            {
                "pool": c.pool,
                "species_id": c.id,
                "species": c.species,
                "kind": kind,
                "library": library,
                "run": r.run,
                "study": x.study_accession,
                "biosample": x.sample_accession,
                "relation": {
                    4: "same BioSample",
                    3: "same study",
                    2: "same strain",
                    1: "other strain",
                }[int(r["level"])],
                "strain": "; ".join(
                    v for v in [str(x.strain), str(x.isolate)] if v not in ("", "nan")
                ),
                "instrument": x.instrument_model,
                "first_public": x.first_public,
                "read_count": int(x.read_count),
                "base_count": int(x.base_count),
                "take": int(take),
                "take_unit": "bases" if kind == "ont" else "pairs",
                "url_1": "https://" + pair[0][0],
                "size_1": pair[0][1],
                "fetch_1": fetch[0],
                "md5_1": pair[0][2],
                "url_2": "https://" + pair[1][0] if len(pair) > 1 else "",
                "size_2": pair[1][1] if len(pair) > 1 else "",
                "fetch_2": fetch[1] if len(pair) > 1 else "",
                "md5_2": pair[1][2] if len(pair) > 1 else "",
                "enzymes": c.hic_enzymes if kind == "hic" else "",
            }
        )
man = pd.DataFrame(rows)


# A pool's libraries: each species' kinds that its pool uses; one Hi-C library per
# enzyme set in the pool.
def uses(row):
    use = cat.loc[cat.id == row.species_id, "use"].iloc[0]
    return row.kind == "ont" or (
        isinstance(use, str) and {"hic": "h", "wgs": "w", "rna": "r"}[row.kind] in use
    )


man = man[man.pool != ""]
man = man[man.apply(uses, axis=1)].copy()
for pool, g in man[man.kind == "hic"].groupby("pool"):
    sets = sorted(set(g.enzymes))
    if len(sets) > 1:
        for e in sets:
            slug = "hic-" + re.sub(r"[^a-z0-9]+", "-", e.lower()).strip("-")
            man.loc[
                (man.pool == pool) & (man.kind == "hic") & (man.enzymes == e), "library"
            ] = slug
man = man.sort_values(["pool", "kind", "species_id", "library", "run"])
# A column always filled last: a line never ends in a tab (pre-commit's
# trailing-whitespace would strip it, and shift the columns).
first = ["pool", "species_id", "species", "kind", "library", "enzymes", "run"]
man = man[
    first
    + [c for c in man.columns if c not in first and c != "first_public"]
    + ["first_public"]
]
man.to_csv(OUT / "runs.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ papers
STUDY_KINDS = (
    runs.assign(study=runs.run.map(meta.study_accession))
    .groupby("study")
    .kind.agg(lambda k: sorted(set(k)))
)
prim = sp_papers[sp_papers.primary]


def clean(text) -> str:
    """A title as text: HTML entities decoded, tags dropped."""
    import html

    return re.sub(r"<[^>]+>", "", html.unescape(html.unescape(str(text)))).strip()


def cite(key):
    p = ptable.loc[key]
    raw = p.get("raw_citation") if hasattr(p, "get") else None
    if isinstance(raw, str) and raw:
        doi = "" if str(p.doi) in ("", "nan", "None") else f" https://doi.org/{p.doi}"
        return clean(raw).rstrip(".") + "." + doi
    authors = str(p.authors or "").rstrip(".")
    parts = [a.strip() for a in authors.split(",") if a.strip()]
    if len(parts) > 6:
        authors = ", ".join(parts[:6]) + ", et al"
    vol = "" if str(p.volume) in ("", "nan", "None") else f" {p.volume}"
    iss = "" if str(p.issue) in ("", "nan", "None") else f"({p.issue})"
    pages = "" if str(p.pages) in ("", "nan", "None") else f":{p.pages}"
    doi = "" if str(p.doi) in ("", "nan", "None") else f" https://doi.org/{p.doi}"
    pmid = "" if str(p.pmid) in ("", "nan", "None") else f" PMID {p.pmid}."
    title = clean(p.title).rstrip(".")
    return f"{authors}. ({p.year}) {title}. {clean(p.journal)}{vol}{iss}{pages}.{doi}{pmid}".replace(
        "..", "."
    )


related = (
    pd.read_pickle(W / "study_related.pkl")
    if (W / "study_related.pkl").exists()
    else pd.DataFrame(columns=["key"])
)
refs = []
for key in sorted(set(sp_papers.key) | set(related.key)):
    p = ptable.loc[key]
    refs.append(
        {
            "key": key,
            "doi": p.doi,
            "pmid": p.pmid,
            "pmcid": p.pmcid,
            "year": p.year,
            "citation": cite(key),
            "preprint": "preprint" in str(p.pub_type).lower(),
        }
    )
refs = pd.DataFrame(refs)
refs.to_csv(OUT / "references.tsv", sep="\t", index=False)
study_refs = prim.groupby("study").key.agg(list).to_dict()
study_also = sp_papers[~sp_papers.primary].groupby("study").key.agg(list).to_dict()


# ------------------------------------------------------------------ the catalog
def studies_of(sp, kind):
    r = runs[(runs.species_taxid == sp) & (runs.kind == kind)]
    return sorted(set(r.run.map(meta.study_accession)))


def runs_of(sp, kind):
    return ",".join(runs[(runs.species_taxid == sp) & (runs.kind == kind)].run)


out = cat.copy()
for kind in ["ont", "hic", "wgs", "rna"]:
    out[f"{kind}_runs"] = out.species_taxid.map(lambda sp, k=kind: runs_of(sp, k))
    out[f"{kind}_studies"] = out.species_taxid.map(
        lambda sp, k=kind: ",".join(studies_of(sp, k))
    )
out["papers"] = out.species_taxid.map(
    lambda sp: ";".join(
        dict.fromkeys(
            k
            for kind in ["ont", "hic", "wgs", "rna"]
            for s in studies_of(sp, kind)
            for k in study_refs.get(s, [])
        )
    )
)
dl = (
    man.assign(
        b=man.fetch_1.astype(float)
        + pd.to_numeric(man.fetch_2, errors="coerce").fillna(0)
    )
    .groupby("species_id")
    .b.sum()
)
out["download_gb"] = out.id.map(dl / 1e9).round(2)
cols = [
    "id",
    "species",
    "species_taxid",
    "group",
    "pool",
    "use",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "strain",
    "biosample",
    "genome_size",
    "size_source",
    "n_chromosomes",
    "ploidy",
    "genetic_code",
    "busco_lineage",
    "chemistry",
    "chemistry_evidence",
    "median_read_q",
    "ont_runs",
    "ont_bases",
    "ont_depth",
    "ont_mean_len",
    "ont_year",
    "ont_model",
    "ont_studies",
    "hic",
    "hic_runs",
    "hic_studies",
    "hic_enzymes",
    "hic_evidence",
    "wgs",
    "wgs_runs",
    "wgs_studies",
    "rna",
    "rna_runs",
    "rna_studies",
    "augustus_model",
    "augustus_shared",
    "reference",
    "reference_level",
    "reference_strain",
    "reference_from",
    "no_ncbi_assembly",
    "is_ref_strain",
    "papers",
    "download_gb",
    "flags",
    "exclude",
]
out = out.rename(columns={"ont_runs": "ont_n_runs"})
cols = [c if c != "ont_runs" else "ont_n_runs" for c in cols]
out["ont_runs"] = out.species_taxid.map(lambda sp: runs_of(sp, "ont"))
cols.insert(cols.index("ont_n_runs") + 1, "ont_runs")
front = ["id", "species", "group", "pool", "exclude", "flags"]
cols = (
    front
    + [c for c in cols if c not in front and c != "species_taxid"]
    + ["species_taxid"]
)
out = out[cols].sort_values(["pool", "id"])
out.to_csv(OUT / "catalog.tsv", sep="\t", index=False)
out.to_pickle(W / "catalog_out.pkl")

# ------------------------------------------------------------------ excluded
ex_sp = out[out.exclude != ""][["id", "species", "exclude"]].rename(
    columns={"exclude": "reason"}
)
ex_sp.insert(0, "what", "species")
ex_runs = bl.rename(columns={"run": "id"}).assign(
    what=lambda d: "run (" + d.kind + ")", species=""
)
ex_runs["species"] = ex_runs.id.map(
    lambda r: meta.loc[r, "scientific_name"] if r in meta.index else ""
)
pd.concat([ex_sp, ex_runs[["what", "id", "species", "reason"]]]).to_csv(
    OUT / "excluded.tsv", sep="\t", index=False
)

# ------------------------------------------------------------------ each pool's files
LIB_TYPE = {"wgs": "wgs", "hic": "hic"}
pools = []
for pool, g in out[out.pool != ""].groupby("pool"):
    d = OUT / "pools" / pool
    d.mkdir(parents=True, exist_ok=True)
    m = man[man.pool == pool]
    with (d / "species.csv").open("w") as h:
        h.write(
            "species,pool,ont,chemistry,genome_size,ploidy,n_chromosomes,busco_lineage,genetic_code,telomere_repeat\n"
        )
        for _, s in g.iterrows():
            size = (
                f"{s.genome_size / 1e6:.1f}m"
                if s.genome_size == s.genome_size
                else "NA"
            )
            nchr = (
                str(int(s.n_chromosomes))
                if s.n_chromosomes == s.n_chromosomes and s.n_chromosomes
                else "NA"
            )
            h.write(
                f"{s.id},{pool},ont/{s.id}.fastq.gz,{s.chemistry},{size},{s.ploidy},{nchr},{s.busco_lineage},{s.genetic_code},NA\n"
            )
    with (d / "libraries.csv").open("w") as h:
        h.write("library,pool,type,fastq_1,fastq_2,condition,replicate,enzymes\n")
        for lib, lg in m[m.kind != "ont"].groupby("library"):
            kind = lg.kind.iloc[0]
            if kind == "rna":
                rep = lib.split("-")[1]
                h.write(
                    f"{lib},{pool},rnaseq,{lib}_R1.fastq.gz,{lib}_R2.fastq.gz,culture,{rep},\n"
                )
            elif kind == "hic":
                e = lg.enzymes.iloc[0]
                e = f'"{e}"' if "," in e else e
                h.write(f"{lib},{pool},hic,{lib}_R1.fastq.gz,{lib}_R2.fastq.gz,,,{e}\n")
            else:
                h.write(f"{lib},{pool},wgs,{lib}_R1.fastq.gz,{lib}_R2.fastq.gz,,,\n")
    models = dict(zip(g.id, g.augustus_model, strict=True))
    common = g.augustus_model.value_counts().index[0]
    names = ", ".join(f"{s.id} ({s.species})" for _, s in g.iterrows())
    (d / "params.yaml").write_text(
        f"# Pool {pool}: {names}.\n"
        "# Run from the pool's data folder, which prepare.py filled (its samplesheets beside the reads):\n"
        f"#     bash <fungi>/scripts/run_pool.sh {pool} <data>\n"
        "input: species.csv\nlibraries: libraries.csv\noutdir: results\n"
        "# The nanopore reads are downloaded to about 60x; the pipeline keeps 50x of the longest and best.\n"
        "ont_max_depth: 50\npublish_dir_mode: link\n"
        f"# AUGUSTUS's model for a species predicted ab initio (one per run): the pool's most common;\n"
        f"# pool.config gives BRAKER3 each species' own.\naugustus_species: {common}\n"
        "# Every species through BRAKER3 with its own model, RNA-seq or not: OrthoDB's fungal proteins\n"
        "# (run_pool.sh passes $ORTHODB_FUNGI when set).\n# orthodb_proteins: /path/to/Fungi.fa.gz\n"
        "# Where tasks cannot reach BUSCO's server: its lineages, downloaded beforehand.\n"
        f"# busco_db: /path/to/busco_downloads   # {', '.join(sorted(set(g.busco_lineage)))}\n"
    )
    mapping = ",\n                ".join(f"'{k}': '{v}'" for k, v in models.items())
    (d / "pool.config").write_text(
        f"// Pool {pool}, beside params.yaml: nextflow run <plexembler> -profile <...> -c pool.config -params-file params.yaml\n"
        "process {\n"
        "    // Each species' closest AUGUSTUS model (the deepest taxon it shares with a species AUGUSTUS\n"
        "    // was trained on), with the pipeline's other arguments: the evidence as hints, no training.\n"
        "    withName: 'BRAKER3' {\n"
        "        ext.args = {\n"
        f"            def models = [\n                {mapping},\n            ]\n"
        '            "--fungus --species=${models[meta.id] ?: params.augustus_species} --useexisting --skipAllTraining"\n'
        "        }\n    }\n"
        "    // Flye and Medaka leave their alignments in the task's folder: run them in scratch.\n"
        "    withName: 'FLYE|MEDAKA' {\n        scratch = true\n    }\n"
        "    // Each task within your machine's or queue's limits:\n"
        "    // resourceLimits = [cpus: 16, memory: 64.GB, time: 48.h]\n"
        "}\n"
    )
    sizes = g.genome_size
    pools.append(
        {
            "pool": pool,
            "tier": "big"
            if pool.startswith("big")
            else ("host" if pool.startswith("host") else "main"),
            "libraries": "+".join(
                {"h": "Hi-C", "w": "WGS", "r": "RNA-seq"}[c] for c in g.use.iloc[0]
            ),
            "n_species": len(g),
            "species": "; ".join(f"{s.id} {s.species}" for _, s in g.iterrows()),
            "genome_mb_min": round(sizes.min() / 1e6, 1),
            "genome_mb_max": round(sizes.max() / 1e6, 1),
            "chemistries": ",".join(sorted(set(g.chemistry))),
            "hic_libraries": ",".join(sorted(set(m[m.kind == "hic"].library))),
            "download_gb": round(
                (
                    m.fetch_1.astype(float).sum()
                    + pd.to_numeric(m.fetch_2, errors="coerce").fillna(0).sum()
                )
                / 1e9,
                1,
            ),
        }
    )
pools = pd.DataFrame(pools)
order = {"main": 0, "big": 1, "host": 2}
lib_order = {
    "Hi-C+WGS+RNA-seq": 0,
    "Hi-C+WGS": 1,
    "Hi-C+RNA-seq": 2,
    "Hi-C": 3,
    "WGS+RNA-seq": 4,
    "WGS": 5,
}
pools = pools.sort_values(
    ["tier", "libraries", "pool"],
    key=lambda c: (
        c.map(order)
        if c.name == "tier"
        else (c.map(lib_order) if c.name == "libraries" else c)
    ),
)
pools.to_csv(OUT / "pools.tsv", sep="\t", index=False)
print(
    len(out),
    "species;",
    len(pools),
    "pools;",
    len(man),
    "runs in the manifest;",
    f"{pools.download_gb.sum():.0f} GB to download in all",
)
print(pools.groupby("tier").download_gb.describe().round(1))
