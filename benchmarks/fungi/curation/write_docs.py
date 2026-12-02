"""fungi/CATALOG.md: the curated list, pool by pool, each species' data and papers;
the excluded species and runs; the references. From write_outputs.py's files."""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
OUT = W.parent if W.parent.name == "fungi" else W.parent / "fungi"
cat = pd.read_pickle(W / "catalog_out.pkl")
man = pd.read_csv(OUT / "runs.tsv", sep="\t", dtype=str)
pools = pd.read_csv(OUT / "pools.tsv", sep="\t")
excluded = pd.read_csv(OUT / "excluded.tsv", sep="\t", dtype=str)
refs = pd.read_csv(OUT / "references.tsv", sep="\t", dtype=str).set_index("key")
sp_papers = pd.read_pickle(W / "study_papers.pkl")
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
manual = (
    pd.read_csv(W / "manual_papers.tsv", sep="\t", dtype=str)
    if (W / "manual_papers.tsv").exists()
    else None
)
searched = (
    pd.read_csv(W / "manual_search.tsv", sep="\t", dtype=str)
    if (W / "manual_search.tsv").exists()
    else None
)

numbers: dict[str, int] = {}


def ref(key: str) -> str:
    if key not in numbers:
        numbers[key] = len(numbers) + 1
    return f"[{numbers[key]}]"


primary = sp_papers[sp_papers.primary].groupby("study").key.agg(list).to_dict()
also = sp_papers[~sp_papers.primary].groupby("study").key.agg(list).to_dict()
none_found = set(searched.study) if searched is not None else set()


likely = set(
    map(
        tuple,
        sp_papers[sp_papers.source.str.contains("likely")][["study", "key"]].values,
    )
)
related_of = (
    pd.read_pickle(W / "study_related.pkl").groupby("study").key.agg(list).to_dict()
    if (W / "study_related.pkl").exists()
    else {}
)


def papers_of(study: str, run_year: int | None = None) -> str:
    keys = primary.get(study, [])
    if not keys:
        text = "no paper found" + (
            " (searched by hand too)" if study in none_found else ""
        )
        if related_of.get(study):
            text += "; related: " + ", ".join(ref(k) for k in related_of[study])
        return text

    def mark(k):
        out = ref(k) + (" (likely)" if (study, k) in likely else "")
        y = (
            pd.to_numeric(refs.loc[k, "year"], errors="coerce")
            if k in refs.index
            else float("nan")
        )
        if run_year and y == y and y < run_year - 1:
            out += f" (published {int(y)}, before the runs' release in {run_year})"
        return out

    text = ", ".join(mark(k) for k in keys)
    more = [k for k in also.get(study, []) if k not in keys][:3]
    if more:
        text += "; also cited by " + ", ".join(ref(k) for k in more)
    return text


REL = {
    "same BioSample": "same BioSample",
    "same study": "same study, same strain",
    "same strain": "same strain, another study",
    "other strain": "**another strain**",
}


def mb(b) -> str:
    return "size unknown" if b != b else f"{b / 1e6:.1f} Mb"


def runs_line(sid: str, kind: str) -> list[str]:
    m = man[(man.species_id == sid) & (man.kind == kind)]
    lines = []
    for study, g in m.groupby("study", sort=False):
        accs = ", ".join(g.run)
        x = meta.loc[g.run.iloc[0]]
        if kind == "ont":
            what = f"{x.instrument_model}, {str(x.first_public)[:4]}"
        else:
            reads = sum(int(r) for r in g.read_count)
            what = f"{x.instrument_model}, {reads / 1e6:.1f}M pairs in all"
        year = int(str(g.first_public.min())[:4])
        lines.append(
            f"{accs} ({what}; {REL[g.relation.iloc[0]]}) in {study}: {papers_of(study, year)}"
        )
    return lines


LIBNAME = {
    "Hi-C+WGS+RNA-seq": "Hi-C, WGS and RNA-seq",
    "Hi-C+WGS": "Hi-C and WGS",
    "Hi-C+RNA-seq": "Hi-C and RNA-seq",
    "Hi-C": "Hi-C",
    "WGS+RNA-seq": "WGS and RNA-seq",
    "WGS": "WGS",
}
TIER = {
    "main": "",
    "big": " (genomes over 100 Mb)",
    "host": " (reads likely holding a host's DNA)",
}

body = []
for _, p in pools.iterrows():
    g = cat[cat.pool == p.pool]
    body.append(f"### {p.pool}{TIER[p.tier]}\n")
    body.append(
        f"{LIBNAME[p.libraries]}; {p.n_species} species of {p.genome_mb_min:g} to {p.genome_mb_max:g} Mb; "
        f"{p.download_gb:g} GB to download. Hi-C libraries: {p.hic_libraries if isinstance(p.hic_libraries, str) else 'none'}.\n"
    )
    for _, s in g.iterrows():
        chrom = (
            f", {int(s.n_chromosomes)} chromosomes"
            if s.n_chromosomes == s.n_chromosomes and s.n_chromosomes
            else ""
        )
        size_note = (
            ""
            if s.size_source == "reference"
            else f" ({s.size_source})"
            if s.size_source
            else ""
        )
        group = {"A": "A", "A+B": "A and B", "B": "B"}[s.group]
        strain = (
            s.strain if isinstance(s.strain, str) and s.strain else "no strain given"
        )
        body.append(
            f"**{s.id}**: *{s.species}* ({s['class'] or s.phylum}; group {group}). "
            f"Isolate {strain}, {s.biosample}. Genome {mb(s.genome_size)}{size_note}{chrom}"
            f"{', ploidy ' + s.ploidy if s.ploidy != 'NA' else ''}; genetic code {s.genetic_code}.\n"
        )
        depth = f"{s.ont_depth:.0f}x" if s.ont_depth == s.ont_depth else "depth unknown"
        q = (
            f", median read Q{s.median_read_q:.1f}"
            if s.median_read_q == s.median_read_q
            else ""
        )
        body.append(
            f"- Nanopore, {s.ont_bases / 1e9:.2f} Gb ({depth}, mean read {s.ont_mean_len / 1e3:.1f} kb), "
            f"chemistry `{s.chemistry}`{q}:"
        )
        body += [f"  {line}" for line in runs_line(s.id, "ont")]
        for kind, label in (("hic", "Hi-C"), ("wgs", "WGS"), ("rna", "RNA-seq")):
            if isinstance(s.use, str) and kind[0] not in s.use and s[kind]:
                body.append(f"- {label}: left out of its pool, whose species lack it.")
                continue
            lines = runs_line(s.id, kind)
            if not lines:
                continue
            extra = (
                f", enzymes `{s.hic_enzymes}` ({s.hic_evidence})"
                if kind == "hic"
                else ""
            )
            body.append(f"- {label}{extra}:")
            body += [f"  {line}" for line in lines]
        if s.reference:
            body.append(
                f"- Compare with {s.reference} ({s.reference_level}, {s.reference_strain}; {s.reference_from})."
            )
        else:
            body.append("- No assembly of the species in NCBI to compare with.")
        body.append(
            f"- BUSCO `{s.busco_lineage}`; BRAKER3 with AUGUSTUS's `{s.augustus_model}` "
            f"(shares *{s.augustus_shared}*)."
        )
        if isinstance(s["flags"], str) and s["flags"]:
            body.append(f"- Note: {s['flags']}.")
        body.append("")

# Pools table
ptable = [
    "| Pool | Libraries | Species | Genomes (Mb) | Download (GB) |",
    "|---|---|---|---|---|",
]
for _, p in pools.iterrows():
    ids = ", ".join(cat[cat.pool == p.pool].id)
    ptable.append(
        f"| [{p.pool}](#{p.pool}) | {p.libraries} | {ids} | {p.genome_mb_min:g}\u2013{p.genome_mb_max:g} | {p.download_gb:g} |"
    )

# Species index, alphabetical
index = [
    "| Species | ID | Group | Pool | Hi-C | WGS | RNA-seq |",
    "|---|---|---|---|---|---|---|",
]
for _, s in cat[cat.pool != ""].sort_values("species").iterrows():

    def tick(k, s=s):
        used = not isinstance(s.use, str) or k[0] in s.use
        return "yes" if s[k] and used else ""

    index.append(
        f"| *{s.species}* | {s.id} | {s.group} | [{s.pool}](#{s.pool}) | {tick('hic')} | {tick('wgs')} | {tick('rna')} |"
    )

# Excluded
ex = ["| What | ID or run | Species | Why |", "|---|---|---|---|"]
for _, e in excluded.iterrows():
    ex.append(
        f"| {e.what} | {e.id} | {e.species if isinstance(e.species, str) else ''} | {e.reason} |"
    )

# Summary numbers
pooled = cat[cat.pool != ""]
with_paper = pooled.papers.fillna("").str.len().gt(0).sum()
summary = [
    f"- **{len(pooled)} species in {len(pools)} pools**, {len(cat) - len(pooled)} more listed but left out (below).",
    f"- Group A (nanopore and Hi-C and/or WGS of one BioSample): {(pooled.group != 'B').sum()} species; "
    f"group B (no NCBI assembly of the species): {pooled.group.str.contains('B').sum()}, "
    f"{(pooled.group == 'A+B').sum()} of them in A too.",
    f"- Hi-C: {(pooled.hic != '').sum()} species; WGS: {(pooled.wgs != '').sum()}; RNA-seq: {(pooled.rna != '').sum()}.",
    f"- Chemistry: {(pooled.chemistry == 'r10').sum()} R10.4.1, {(pooled.chemistry == 'r9').sum()} R9, "
    f"{(pooled.chemistry == 'NA').sum()} left to the pipeline (`NA`).",
    "- Phyla: "
    + ", ".join(
        f"{k or 'unclassified'} {v}" for k, v in pooled.phylum.value_counts().items()
    )
    + ".",
    f"- Papers: {with_paper} species have at least one paper behind their data; {len(numbers) if numbers else 0} references.",
    f"- Download: {pools.download_gb.sum():.0f} GB for every pool, {pools.download_gb.median():.0f} GB for the median pool.",
]

refs_md = []
for key, n in sorted(numbers.items(), key=lambda kv: kv[1]):
    r = refs.loc[key]
    pre = " Preprint." if str(r.preprint) == "True" else ""
    refs_md.append(f"{n}. {r.citation}{pre}")

doc = f"""# Fungal species for plexembler: the curated list

The species of ENA whose public reads can run through plexembler, as found on
30 November 2026, in two groups:

- **A**: nanopore reads, and Hi-C and/or WGS pairs, of **one BioSample**: the
  isolate's own data only. RNA-seq when there is some of the same BioSample,
  study or strain.
- **B**: species with **no assembly in NCBI**, with nanopore reads and Hi-C
  and/or WGS pairs of the species, of any strain (each mismatch noted).

Each species is in one pool of species of other genera, of similar genome sizes
and with the same libraries. How the list was made, and how to run a pool, are
in [README.md](README.md); the same data as tables are `catalog.tsv` (a
species a row), `runs.tsv` (a run a row) and `pools.tsv`.

## In numbers

{chr(10).join(summary).replace(f"{len(numbers) if numbers else 0} references", "{NREFS} references")}

## The pools

Pools come in three tiers: the main pools, by library type; pools of genomes
over 100 Mb (`big-`); and pools of species whose reads likely hold a host's DNA
(`host-`). A pool's Hi-C library is one library a restriction enzyme set
(`hic-dpnii`, `hic-dpnii-hinfi`, `hic-msei`, `hic-none`) when its species' Hi-C
used different enzymes.

{chr(10).join(ptable)}

## Every species

{chr(10).join(index)}

## The species, pool by pool

Each run's relation to the isolate: *same BioSample*; *same study, same strain*;
*same strain, another study*; or **another strain** (group B only). The papers
are the ones that report the run's study: its BioProject's own publication, or
the paper that cites its accessions; numbers refer to the
[references](#references).

{chr(10).join(body)}

## Left out

Species of the list not in a pool, and runs set aside after their reads were
checked (their names, qualities, ligation junctions or pairs' distances).

{chr(10).join(ex)}

## References

{chr(10).join(refs_md)}
"""
doc = doc.replace("{NREFS}", str(len(numbers)))
(OUT / "CATALOG.md").write_text(doc)
print(len(doc.splitlines()), "lines;", len(numbers), "references cited")
