"""A second search for the studies without a paper: the identifiers papers cite
instead of a BioProject. Europe PMC full text for each study's GEO series (its
alias), its DDBJ/ENA submission accessions, its assemblies' GenBank WGS masters and
GCA accessions (any BioProject with the same BioSample), and the BioSamples and
runs of its nanopore and Hi-C data. Appends to work/study_links.pkl, papers.pkl.
"""

import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
missing = pd.read_csv(W / "studies_without_paper.tsv", sep="\t")
runs = pd.read_pickle(W / "selected_runs.pkl")
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
runs = runs.assign(study=runs.run.map(meta.study_accession))
asm = pd.read_pickle(W / "assemblies.pkl")
S = requests.Session()


def call(params):
    for attempt in range(6):
        try:
            r = S.get(EPMC, params=params, timeout=(20, 120))
            if r.status_code == 200:
                return r.json()
        except requests.RequestException:
            pass
        time.sleep(2 + 3 * attempt)
    return None


# Each study's other identifiers.
info = {}
for study in sorted(set(missing.study.dropna().astype(str)) - {""}):
    r = runs[runs.study == study]
    m = meta.loc[r.run]
    terms = set()
    # ENA's study record: alias (GSE...), submission accessions.
    try:
        x = S.get(
            "https://www.ebi.ac.uk/ena/portal/api/search",
            params={
                "result": "study",
                "query": f'study_accession="{study}"',
                "fields": "study_alias,secondary_study_accession,study_title",
                "format": "json",
            },
            timeout=60,
        ).json()
    except Exception:
        x = []
    for y in x:
        if re.match(r"^GSE\d+$", str(y.get("study_alias", ""))):
            terms.add(y["study_alias"])
    for sub in (
        set(m.submission_accession.dropna()) if "submission_accession" in m else set()
    ):
        if re.match(r"^(DRA|ERA|SRA)\d+$", str(sub)) and str(sub).startswith("DRA"):
            terms.add(sub)
    # Assemblies of the same BioSamples (the paper's genome, under any BioProject).
    samples = set(m.sample_accession)
    for _, a in asm[asm.biosample.isin(samples) | (asm.bioproject == study)].iterrows():
        terms.add(a.assembly_accession.split(".")[0])
        if str(a.wgs_master) not in ("na", "nan"):
            terms.add(re.sub(r"\.\d+$", "", a.wgs_master))
    # The nanopore and Hi-C data's BioSamples and runs.
    for _, rr in r[r.kind.isin(["ont", "hic"])].iterrows():
        terms.add(rr.run)
        terms.add(meta.loc[rr.run, "sample_accession"])
    info[study] = sorted(t for t in terms if t)
print(sum(len(v) for v in info.values()), "terms for", len(info), "studies", flush=True)


def search(item):
    study, term = item
    j = call(
        {"query": f'"{term}"', "format": "json", "pageSize": 10, "resultType": "lite"}
    )
    if not j:
        return []
    return [
        (
            study,
            f"europepmc '{term}'",
            "pmid" if x.get("pmid") else "doi",
            x.get("pmid") or x.get("doi"),
        )
        for x in j["resultList"]["result"]
        if x.get("pmid") or x.get("doi")
    ]


items = [(s, t) for s, ts in info.items() for t in ts]
found = []
with ThreadPoolExecutor(4) as ex:
    for hits in ex.map(search, items):
        found.extend(hits)
new = pd.DataFrame(
    found, columns=["study", "source", "id_type", "id"]
).drop_duplicates()
print(
    len(new),
    "new links for",
    new.study.nunique() if len(new) else 0,
    "studies",
    flush=True,
)
links = pd.concat([pd.read_pickle(W / "study_links.pkl"), new]).drop_duplicates()
links.to_pickle(W / "study_links.pkl")

old = pd.read_pickle(W / "papers.pkl")
qs = (
    [
        f"EXT_ID:{p} AND SRC:MED" if t == "pmid" else f'DOI:"{p}"'
        for t, p in zip(new.id_type, new.id, strict=True)
    ]
    if len(new)
    else []
)
qs = sorted(set(qs) - set(old["query"]))
rows = []
for q in qs:
    j = call({"query": q, "format": "json", "resultType": "core", "pageSize": 1})
    res = (j or {}).get("resultList", {}).get("result", [])
    if not res:
        rows.append({"query": q})
        continue
    res = res[0]
    ji = res.get("journalInfo", {})
    rows.append(
        {
            "query": q,
            "pmid": res.get("pmid"),
            "pmcid": res.get("pmcid"),
            "doi": res.get("doi"),
            "title": re.sub(r"<[^>]+>", "", res.get("title", "")).rstrip("."),
            "authors": res.get("authorString", ""),
            "journal": ji.get("journal", {}).get("isoabbreviation")
            or ji.get("journal", {}).get("title")
            or res.get("bookOrReportDetails", {}).get("publisher", ""),
            "year": res.get("pubYear"),
            "volume": ji.get("volume"),
            "issue": ji.get("issue"),
            "pages": res.get("pageInfo"),
            "pub_type": ";".join(res.get("pubTypeList", {}).get("pubType", [])),
            "first_pub": res.get("firstPublicationDate"),
        }
    )
pd.concat([old, pd.DataFrame(rows)], ignore_index=True).drop_duplicates(
    "query", keep="last"
).to_pickle(W / "papers.pkl")
print(len(rows), "papers resolved", flush=True)
