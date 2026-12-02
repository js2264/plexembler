"""The web search's findings (work/paper_batch_*_results.tsv), into the papers:
verified and likely papers become their study's (likely ones marked), related ones
are cited as related; every searched study is recorded. Each DOI or PMID resolved
with Europe PMC. -> work/manual_papers.tsv, work/manual_search.tsv, work/papers.pkl
"""

import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
rows = []
for f in sorted(W.glob("paper_batch_*_results.tsv")):
    for line in f.read_text().splitlines()[1:]:
        cells = line.split("\t")
        if len(cells) < 6 or not cells[0].startswith("PRJ"):
            continue
        study, status, doi, pmid, citation, evidence = (c.strip() for c in cells[:6])
        rows.append(
            {
                "study": study,
                "status": status.lower(),
                "doi": doi,
                "pmid": pmid,
                "citation": citation,
                "evidence": evidence,
                "batch": f.name,
            }
        )
found = pd.DataFrame(
    rows, columns=["study", "status", "doi", "pmid", "citation", "evidence", "batch"]
)
if found.empty:
    sys.exit("no web search results (work/paper_batch_*_results.tsv): nothing to add")
found.to_csv(W / "manual_search.tsv", sep="\t", index=False)
print(found.status.value_counts().to_dict())

old = pd.read_pickle(W / "papers.pkl")


def resolve(doi: str, pmid: str):
    queries = []
    if pmid and pmid.isdigit():
        queries.append(f"EXT_ID:{pmid} AND SRC:MED")
    if doi:
        doi = re.sub(r"^https?://(dx\.)?doi\.org/", "", doi)
        queries.append(f'DOI:"{doi}"')
    for q in queries:
        for _attempt in range(4):
            try:
                r = requests.get(
                    EPMC,
                    params={
                        "query": q,
                        "format": "json",
                        "resultType": "core",
                        "pageSize": 1,
                    },
                    timeout=60,
                )
                res = r.json()["resultList"]["result"]
                break
            except Exception:
                time.sleep(3)
        else:
            res = []
        if res:
            res = res[0]
            ji = res.get("journalInfo", {})
            return q, {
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
    return None, None


manual, new_papers, unresolved = [], [], []
# Corrections after reading the searchers' notes: a paper that reuses a study's data
# without reporting it is related, not the study's.
DOWNGRADE = {
    "PRJNA455446": "related"
}  # mBio 2021 reuses JGI's RNA-seq, which has no paper of its own
found["status"] = [
    DOWNGRADE.get(s, st) for s, st in zip(found.study, found.status, strict=True)
]
for _, r in found[found.status.isin(["verified", "likely", "related"])].iterrows():
    q, paper = resolve(r.doi, r.pmid)
    if paper is None and r.citation:
        # Not in Europe PMC (a journal it does not index): the searcher's citation, as given.
        doi = re.sub(r"^https?://(dx\.)?doi\.org/", "", r.doi)
        q = f'DOI:"{doi}"' if doi else f"CITATION:{r.citation[:80]}"
        year = re.search(r"\((\d{4})\)", r.citation)
        paper = {
            "query": q,
            "doi": doi or None,
            "pmid": None,
            "pmcid": None,
            "raw_citation": r.citation,
            "title": r.citation,
            "year": year.group(1) if year else None,
            "pub_type": "",
        }
    if paper is None:
        unresolved.append((r.study, r.doi, r.pmid, r.citation))
        continue
    if q not in set(old["query"]):
        new_papers.append(paper)
    ident = paper["pmid"] or paper["doi"]
    manual.append(
        {"study": r.study, "id": ident, "note": r.status, "evidence": r.evidence}
    )
pd.DataFrame(manual).to_csv(W / "manual_papers.tsv", sep="\t", index=False)
pd.concat([old, pd.DataFrame(new_papers)], ignore_index=True).drop_duplicates(
    "query", keep="last"
).to_pickle(W / "papers.pkl")
print(
    len(manual),
    "papers from the web search;",
    len(new_papers),
    "new to papers.pkl;",
    len(unresolved),
    "unresolved:",
)
for u in unresolved:
    print("  ", *u)
