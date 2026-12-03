"""Selected short-read runs that would be wrong despite their label: mate-pair and
jumping libraries, linked reads, Hi-C labelled WGS, RNA labelled DNA, runs ENA does
not serve as two FASTQ files. Appends to work/blacklist.tsv; prints what it added."""

import re
from pathlib import Path

import pandas as pd

W = Path(__file__).resolve().parent.parent / "work"
runs = pd.read_pickle(W / "selected_runs.pkl")
m = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
bl = pd.read_csv(W / "blacklist.tsv", sep="\t")
added = []
MATE = re.compile(
    r"mate[- ]?pair|matepair|\bjump|chromium|10x|linked[- ]read|stlfr|tell-?seq", re.I
)
HIC = re.compile(r"(?<![a-z])hi-?c(?![a-z])|omni-?c|micro-?c", re.I)
RNA = re.compile(
    r"(?<![a-z])rna(?![a-z])|(?<![a-z])rna[0-9_-]|transcriptom|tn-?seq", re.I
)
for _, r in runs[runs.kind.isin(["wgs", "hic", "rna"])].iterrows():
    x = m.loc[r.run]
    files = [
        f
        for f in str(x.fastq_ftp).split(";")
        if f.endswith(("_1.fastq.gz", "_2.fastq.gz"))
    ]
    if len(files) != 2:
        added.append(
            (r.run, r.kind, "ENA serves no pair of FASTQ files (_1, _2) for it")
        )
        continue
    if r.kind != "wgs":
        continue
    txt = " | ".join(
        str(x[c])
        for c in [
            "library_name",
            "experiment_title",
            "library_construction_protocol",
            "library_selection",
        ]
        if str(x[c]) not in ("", "nan")
    )
    nl = pd.to_numeric(x.nominal_length, errors="coerce")
    if MATE.search(txt) or (nl == nl and 1500 < nl < 100_000):
        added.append(
            (
                r.run,
                "wgs",
                f"a mate-pair, jumping or linked-read library ({txt[:80]}; nominal length {nl:g})",
            )
        )
    elif HIC.search(txt):
        added.append((r.run, "wgs", f"a Hi-C library labelled WGS ({txt[:80]})"))
    elif RNA.search(str(x.library_name)) or "RNA Library Prep" in txt:
        added.append(
            (r.run, "wgs", f"named or prepared as RNA, labelled WGS ({txt[:80]})")
        )
# A study whose run failed: its other runs of the species, judged at once (they share
# their submission's shape: single FASTQ files, jumping libraries, RNA names).
import requests  # noqa: E402

FIELDS = "run_accession,fastq_ftp,nominal_length,library_name,experiment_title,library_construction_protocol,library_selection,library_strategy"
for run, kind, _ in list(added):
    x = m.loc[run]
    q = f'study_accession="{x.study_accession}" AND tax_eq({x.tax_id})'
    r = requests.post(
        "https://www.ebi.ac.uk/ena/portal/api/search",
        data={
            "result": "read_run",
            "query": q,
            "fields": FIELDS,
            "limit": 0,
            "format": "json",
        },
        timeout=(30, 300),
    )
    for y in r.json() if r.ok else []:
        if y["run_accession"] == run:
            continue
        files = [
            f
            for f in y.get("fastq_ftp", "").split(";")
            if f.endswith(("_1.fastq.gz", "_2.fastq.gz"))
        ]
        txt = " | ".join(
            str(y.get(c, ""))
            for c in [
                "library_name",
                "experiment_title",
                "library_construction_protocol",
                "library_selection",
            ]
        )
        nl = pd.to_numeric(y.get("nominal_length"), errors="coerce")
        if len(files) != 2:
            added.append(
                (
                    y["run_accession"],
                    kind,
                    "ENA serves no pair of FASTQ files (_1, _2) for it",
                )
            )
        elif kind == "wgs" and (MATE.search(txt) or (nl == nl and 1500 < nl < 100_000)):
            added.append(
                (
                    y["run_accession"],
                    kind,
                    f"a mate-pair, jumping or linked-read library (nominal length {nl:g})",
                )
            )
        elif kind == "wgs" and (
            RNA.search(str(y.get("library_name", ""))) or "RNA Library Prep" in txt
        ):
            added.append(
                (
                    y["run_accession"],
                    kind,
                    f"named or prepared as RNA, labelled WGS ({txt[:60]})",
                )
            )
for run, kind, reason in [
    (a, "wgs", b)
    for a, b in [
        (
            "SRR27322279",
            "its title names another species (Morchella eohespera) than its sample (M. norvegiensis)",
        ),
        ("SRR8526367", "a Tn-seq library labelled WGS"),
    ]
]:
    added.append((run, kind, reason))
new = pd.DataFrame(added, columns=["run", "kind", "reason"]).drop_duplicates("run")
new = new[~new.run.isin(bl.run)]
pd.concat([bl, new]).to_csv(W / "blacklist.tsv", sep="\t", index=False)
print(len(new), "added")
for _, r in new.iterrows():
    print(" ", r.run, r.kind, r.reason[:150])
