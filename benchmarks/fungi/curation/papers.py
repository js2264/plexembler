"""The papers behind each selected study: NCBI BioProject records and links, the
study's assemblies' PubMed IDs, Europe PMC's full-text search for the accessions;
then each paper's citation from Europe PMC. -> work/study_papers.pkl, work/papers.pkl
"""

import re
import sys
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
S = requests.Session()


def call(url, params, tries=6, post=False):
    for attempt in range(tries):
        try:
            r = (S.post if post else S.get)(
                url,
                params=None if post else params,
                data=params if post else None,
                timeout=(20, 180),
            )
            if r.status_code == 200:
                return r
            if r.status_code == 429:
                time.sleep(2 + attempt * 3)
                continue
        except requests.RequestException:
            pass
        time.sleep(2 + attempt * 3)
    raise RuntimeError(f"{url} {str(params)[:200]}")


runs = pd.read_pickle(W / "selected_runs.pkl")
meta = pd.read_pickle(W / "meta.pkl")
runs = runs.merge(
    meta[["run_accession", "study_accession", "secondary_study_accession"]],
    left_on="run",
    right_on="run_accession",
)
all_studies = sorted(set(runs.study_accession) - {""})
SEARCHED = W / "searched_studies.txt"
done = set(SEARCHED.read_text().split()) if SEARCHED.exists() else set()
if not done and (W / "study_links.pkl").exists():
    # The first run searched every study of its selection: those it linked, and the rest.
    done = (
        set(pd.read_pickle(W / "study_links.pkl").study)
        | set(x for x in (W / "first_studies.txt").read_text().split())
        if (W / "first_studies.txt").exists()
        else set()
    )
studies = [s for s in all_studies if s not in done]
print(len(all_studies), "studies;", len(studies), "to search", flush=True)

# --- NCBI BioProject: UIDs, submitter-recorded publications, links to PubMed.
uid_of = {}
for i in range(0, len(studies), 100):
    chunk = studies[i : i + 100]
    term = " OR ".join(f"{s}[PRJA]" for s in chunk)
    r = call(
        EU + "esearch.fcgi",
        {"db": "bioproject", "term": term, "retmax": 500, "retmode": "json"},
        post=True,
    )
    ids = r.json()["esearchresult"]["idlist"]
    if not ids:
        continue
    r = call(
        EU + "esummary.fcgi",
        {"db": "bioproject", "id": ",".join(ids), "retmode": "json"},
        post=True,
    )
    res = r.json()["result"]
    for uid in res.get("uids", []):
        uid_of[res[uid]["project_acc"]] = uid
    time.sleep(0.4)
print(len(uid_of), "BioProject UIDs", flush=True)

found = []  # (study, kind, id) kind: pmid|doi
uids = list(uid_of.items())
for i in range(0, len(uids), 100):
    chunk = uids[i : i + 100]
    r = call(
        EU + "efetch.fcgi",
        {"db": "bioproject", "id": ",".join(u for _, u in chunk), "retmode": "xml"},
        post=True,
    )
    root = ET.fromstring(r.content)
    for doc in root.iter("DocumentSummary"):
        acc = doc.find(".//ArchiveID")
        acc = acc.get("accession") if acc is not None else None
        for pub in doc.iter("Publication"):
            pid, db = pub.get("id", ""), (pub.findtext("DbType") or "")
            if db == "ePubmed" and pid.isdigit():
                found.append((acc, "bioproject record", "pmid", pid))
            elif db == "eDOI" or pid.startswith("10."):
                found.append((acc, "bioproject record", "doi", pid))
    time.sleep(0.4)
    params = [("dbfrom", "bioproject"), ("db", "pubmed"), ("retmode", "json")] + [
        ("id", u) for _, u in chunk
    ]
    r = call(EU + "elink.fcgi", dict(params) | {"id": [u for _, u in chunk]})
    for ls in r.json().get("linksets", []):
        src = ls["ids"][0]
        acc = next((a for a, u in chunk if u == str(src)), None)
        for db in ls.get("linksetdbs", []):
            for pm in db.get("links", []):
                found.append((acc, "bioproject link", "pmid", str(pm)))
    time.sleep(0.4)
print(len(found), "NCBI links", flush=True)

# --- Assemblies of the same BioProjects: accession and PubMed IDs.
asm = pd.read_pickle(W / "assemblies.pkl")
asm_by_bp = asm[asm.bioproject.isin(studies)]
for _, a in asm_by_bp.iterrows():
    for pm in str(a.pubmed_id).split(";"):
        if pm.strip().isdigit():
            found.append(
                (a.bioproject, f"assembly {a.assembly_accession}", "pmid", pm.strip())
            )


# --- Europe PMC: each study's accessions, and its assemblies', in full text.
def epmc_hits(term):
    r = call(
        EPMC,
        {"query": f'"{term}"', "format": "json", "pageSize": 25, "resultType": "lite"},
    )
    return [
        (x.get("pmid"), x.get("doi"), x.get("pubYear"))
        for x in r.json()["resultList"]["result"]
    ]


terms = []
sec = (
    runs.drop_duplicates("study_accession")
    .set_index("study_accession")
    .secondary_study_accession.to_dict()
)
for s in studies:
    terms.append((s, s))
    if sec.get(s):
        terms.append((s, sec[s]))
for _, a in asm_by_bp.iterrows():
    terms.append((a.bioproject, a.assembly_accession.split(".")[0]))


def search(item):
    study, term = item
    try:
        return [
            (study, f"europepmc '{term}'", "pmid" if pm else "doi", pm or doi)
            for pm, doi, _ in epmc_hits(term)
            if pm or doi
        ]
    except RuntimeError:
        return [(study, f"europepmc '{term}' FAILED", "", "")]


with ThreadPoolExecutor(4) as ex:
    for hits in ex.map(search, terms):
        found.extend(hits)
print(len(found), "links in all", flush=True)
links = pd.DataFrame(
    found, columns=["study", "source", "id_type", "id"]
).drop_duplicates()
links = links[links.id != ""]
if (W / "study_links.pkl").exists():
    links = pd.concat([pd.read_pickle(W / "study_links.pkl"), links]).drop_duplicates()
links.to_pickle(W / "study_links.pkl")
SEARCHED.write_text("\n".join(sorted(done | set(studies))))

# --- Each paper's citation.
pmids = sorted(set(links[links.id_type == "pmid"].id))
dois = sorted(set(links[links.id_type == "doi"].id))
papers = []


def cite(q):
    r = call(EPMC, {"query": q, "format": "json", "resultType": "core", "pageSize": 1})
    res = r.json()["resultList"]["result"]
    return res[0] if res else None


old = (
    pd.read_pickle(W / "papers.pkl")
    if (W / "papers.pkl").exists()
    else pd.DataFrame(columns=["query"])
)
qs = [f"EXT_ID:{p} AND SRC:MED" for p in pmids] + [f'DOI:"{d}"' for d in dois]
qs = [q for q in qs if q not in set(old["query"])]
with ThreadPoolExecutor(4) as ex:
    for q, res in zip(qs, ex.map(cite, qs), strict=True):
        if not res:
            papers.append({"query": q})
            continue
        ji = res.get("journalInfo", {})
        papers.append(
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
pp = pd.concat([old, pd.DataFrame(papers)], ignore_index=True).drop_duplicates(
    "query", keep="last"
)
pp.to_pickle(W / "papers.pkl")
print(
    len(pp),
    "papers;",
    pp.title.isna().sum() if "title" in pp else 0,
    "unresolved",
    flush=True,
)
