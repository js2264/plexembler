"""A third search for the studies without a paper: the GenBank accessions of their
assemblies' sequences (a complete genome's chromosomes are cited as AP024443 to
AP024451, not by BioProject), and the RefSeq GCF accession. Europe PMC full text.
Appends to work/study_links.pkl and work/papers.pkl.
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
missing = pd.read_csv(W / "studies_without_paper_curated.tsv", sep="\t")
runs = pd.read_pickle(W / "selected_runs.pkl")
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
runs = runs.assign(
    study=runs.run.map(meta.study_accession), sample=runs.run.map(meta.sample_accession)
)
asm = pd.read_pickle(W / "assemblies.pkl")
S = requests.Session()


def get(url, **kw):
    for attempt in range(5):
        try:
            r = S.get(url, timeout=(20, 120), **kw)
            if r.status_code == 200:
                return r
        except requests.RequestException:
            pass
        time.sleep(2 + 3 * attempt)
    return None


terms = []
for study in missing.study:
    samples = set(runs[runs.study == study]["sample"])
    for _, a in asm[asm.biosample.isin(samples) | (asm.bioproject == study)].iterrows():
        if str(a.gbrs_paired_asm).startswith("GCF_"):
            terms.append((study, a.gbrs_paired_asm.split(".")[0]))
        base = a.ftp_path.rstrip("/").split("/")[-1]
        r = get(f"{a.ftp_path}/{base}_assembly_report.txt")
        if r is None:
            continue
        accs = [
            line.split("\t")[4]
            for line in r.text.splitlines()
            if not line.startswith("#")
            and len(line.split("\t")) > 4
            and line.split("\t")[1] == "assembled-molecule"
        ]
        for acc in accs[:2]:  # the first chromosomes: a paper cites the range's first
            if re.match(r"^[A-Z]{1,2}\d{5,6}\.\d+$", acc):
                terms.append((study, acc.split(".")[0]))
print(
    len(terms),
    "sequence accessions for",
    len({s for s, _ in terms}),
    "studies",
    flush=True,
)


def search(item):
    study, term = item
    r = get(
        EPMC,
        params={
            "query": f'"{term}"',
            "format": "json",
            "pageSize": 10,
            "resultType": "lite",
        },
    )
    if r is None:
        return []
    return [
        (
            study,
            f"europepmc '{term}'",
            "pmid" if x.get("pmid") else "doi",
            x.get("pmid") or x.get("doi"),
        )
        for x in r.json()["resultList"]["result"]
        if x.get("pmid") or x.get("doi")
    ]


found = []
with ThreadPoolExecutor(4) as ex:
    for hits in ex.map(search, terms):
        found.extend(hits)
new = pd.DataFrame(
    found, columns=["study", "source", "id_type", "id"]
).drop_duplicates()
print(
    len(new), "links for", new.study.nunique() if len(new) else 0, "studies", flush=True
)
pd.concat([pd.read_pickle(W / "study_links.pkl"), new]).drop_duplicates().to_pickle(
    W / "study_links.pkl"
)

old = pd.read_pickle(W / "papers.pkl")
qs = sorted(
    {
        f"EXT_ID:{p} AND SRC:MED" if t == "pmid" else f'DOI:"{p}"'
        for t, p in zip(new.id_type, new.id, strict=True)
    }
    - set(old["query"])
)
rows = []
for q in qs:
    r = get(
        EPMC, params={"query": q, "format": "json", "resultType": "core", "pageSize": 1}
    )
    res = r.json()["resultList"]["result"] if r is not None else []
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
