"""Each study's papers, ranked: the submitter's BioProject record, NCBI's BioProject
link, the accession in a paper's text (Europe PMC), the assembly's PubMed ID; none
published more than a year before the data, unless the BioProject names it.
-> work/study_papers.pkl (study, rank, paper key, source), work/paper_table.pkl
"""

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
links = pd.read_pickle(W / "study_links.pkl")
papers = pd.read_pickle(W / "papers.pkl")
extra = (
    W / "manual_papers.tsv"
)  # study, doi or pmid, source note: found by hand (web search)
runs = pd.read_pickle(W / "selected_runs.pkl")
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
runs = runs.assign(
    study=runs.run.map(meta.study_accession),
    first_public=runs.run.map(meta.first_public),
)
data_year = runs.groupby("study").first_public.min().str[:4].astype(float)

# One row per paper, keyed by DOI (else PMID).
papers = papers[papers.title.notna()].copy()
papers["key"] = (
    papers.doi.fillna("")
    .str.lower()
    .where(papers.doi.fillna("") != "", "pmid:" + papers.pmid.fillna(""))
)
papers.loc[papers.key.isin(["", "pmid:"]), "key"] = "cite:" + papers["query"]
by_pmid = (
    papers.dropna(subset=["pmid"])
    .drop_duplicates("pmid")
    .set_index("pmid")
    .key.to_dict()
)
by_doi = (
    papers.dropna(subset=["doi"])
    .assign(d=lambda d: d.doi.str.lower())
    .drop_duplicates("d")
    .set_index("d")
    .key.to_dict()
)
table = papers.drop_duplicates("key").set_index("key")

RANK = {
    "bioproject record": 0,
    "bioproject link": 1,
    "manual": 1,
    "europepmc": 2,
    "assembly": 3,
}
rows, related = [], []
if extra.exists():
    for _, e in pd.read_csv(extra, sep="\t", dtype=str).iterrows():
        links = pd.concat(
            [
                links,
                pd.DataFrame(
                    [
                        {
                            "study": e.study,
                            "source": "manual " + str(e.get("note", "")),
                            "id_type": "doi" if str(e.id).startswith("10.") else "pmid",
                            "id": e.id,
                        }
                    ]
                ),
            ]
        )
for _, link in links.iterrows():
    key = (
        by_pmid.get(link.id)
        if link.id_type == "pmid"
        else by_doi.get(str(link.id).lower())
    )
    if key is None or key not in table.index:
        continue
    p = table.loc[key]
    kind = (
        link.source.split()[0]
        if not link.source.startswith("bioproject")
        else " ".join(link.source.split()[:2])
    )
    rank = RANK.get(kind, 4)
    if kind == "manual" and "related" in link.source:
        related.append({"study": link.study, "key": key})
        continue
    y = pd.to_numeric(p.year, errors="coerce")
    dy = data_year.get(link.study, float("nan"))
    # A paper found through an assembly (its PubMed ID, GCA, WGS master, sequences) and
    # more than a year older than the data is a species' description, cited by its type
    # strain's genome, not the data's. One citing the study itself (BioProject, SRA study,
    # runs, BioSamples, GEO) stands, whatever its year: data are often released late.
    direct = re.search(r"'(PRJ|SRP|ERP|DRP|SRR|ERR|DRR|SAM|GSE|DRA)", link.source)
    if (
        rank >= 2
        and not direct
        and y == y
        and dy is not None
        and dy == dy
        and y < dy - 1
    ):
        continue
    preprint = "preprint" in str(p.pub_type).lower()
    rows.append(
        {
            "study": link.study,
            "key": key,
            "source": link.source,
            "rank": rank,
            "year": y,
            "preprint": preprint,
        }
    )
sp = (
    pd.DataFrame(rows)
    .sort_values(["study", "rank", "preprint", "year"])
    .drop_duplicates(["study", "key"])
)
sp["order"] = sp.groupby("study").cumcount()
# A study's primary papers: its best-ranked source's, two at most; the rest cite it.
best = sp.groupby("study")["rank"].transform("min")
sp["primary"] = (sp["rank"] == best) & (sp.groupby(["study", "rank"]).cumcount() < 2)
sp.to_pickle(W / "study_papers.pkl")
pd.DataFrame(related, columns=["study", "key"]).drop_duplicates().to_pickle(
    W / "study_related.pkl"
)
table.to_pickle(W / "paper_table.pkl")

studies = runs.groupby(["kind", "study"]).size().reset_index()[["kind", "study"]]
studies["has_paper"] = studies.study.isin(sp.study)
print(studies.groupby("kind").has_paper.agg(["sum", "size"]))
missing = studies[~studies.has_paper]
missing.to_csv(W / "studies_without_paper.tsv", sep="\t", index=False)
print(
    len(missing),
    "study-kind pairs without a paper;",
    missing.study.nunique(),
    "studies",
)
