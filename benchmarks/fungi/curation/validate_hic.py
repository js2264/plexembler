"""Are these runs proximity ligation? Each run's first pairs mapped to its species'
reference (mappy): Hi-C and Omni-C pairs land far apart or on two sequences, WGS
pairs within an insert's length. -> work/hic_validation.tsv

venv/bin/python curation/validate_hic.py RUN[:ASSEMBLY] ...
"""

import sys
import time
import zlib
from pathlib import Path

import mappy
import pandas as pd
import requests

W = Path(__file__).resolve().parent.parent / "work"
REFS = W / "refs"
REFS.mkdir(exist_ok=True)
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
asm = pd.read_pickle(W / "assemblies.pkl")
facts = pd.read_pickle(W / "facts.pkl").set_index("species_taxid")
sel = pd.read_pickle(W / "selection.pkl")
runs = pd.read_pickle(W / "selected_runs.pkl")


def get(url, start=None, end=None):
    h = {"Range": f"bytes={start}-{end}"} if start is not None else {}
    for _attempt in range(5):
        try:
            r = requests.get(url, headers=h, timeout=(20, 300))
            if r.status_code in (200, 206):
                return r.content
        except requests.RequestException:
            pass
        time.sleep(5)
    raise RuntimeError(url)


def records(gz):
    data = zlib.decompressobj(31).decompress(gz)
    lines = data.split(b"\n")
    out = []
    for i in range(0, len(lines) - 4, 4):
        h, s, _p, q = lines[i : i + 4]
        if not h.startswith(b"@") or len(s) != len(q):
            break
        out.append((h.split()[0].split(b"/")[0], s.decode()))
    return out


def reference(acc):
    a = asm[asm.assembly_accession == acc].iloc[0]
    base = a.ftp_path.rstrip("/").split("/")[-1]
    path = REFS / f"{base}_genomic.fna.gz"
    if not path.exists():
        path.write_bytes(get(f"{a.ftp_path}/{base}_genomic.fna.gz"))
    return path


out = []
for item in sys.argv[1:]:
    run, _, acc = item.partition(":")
    m = meta.loc[run] if run in meta.index else None
    if not acc:
        sp = runs[runs.run == run].species_taxid.iloc[0]
        acc = facts.loc[sp, "ref_accession"]
    urls = [
        "https://" + u
        for u in (m.fastq_ftp if m is not None else "").split(";")
        if u.endswith(("_1.fastq.gz", "_2.fastq.gz"))
    ]
    if m is None or len(urls) != 2:
        r = requests.get(
            "https://www.ebi.ac.uk/ena/portal/api/filereport",
            params={
                "accession": run,
                "result": "read_run",
                "fields": "fastq_ftp",
                "format": "tsv",
            },
            timeout=60,
        )
        urls = [
            "https://" + u
            for u in r.text.splitlines()[1].split("\t")[-1].split(";")
            if u.endswith(("_1.fastq.gz", "_2.fastq.gz"))
        ]
    r1, r2 = (records(get(u, 0, 1_500_000)) for u in urls)
    n = min(len(r1), len(r2), 6000)
    aligner = mappy.Aligner(str(reference(acc)), preset="sr")
    both = diff = far = near = 0
    for (_n1, s1), (_n2, s2) in zip(r1[:n], r2[:n], strict=True):
        h1 = next((h for h in aligner.map(s1) if h.is_primary), None)
        h2 = next((h for h in aligner.map(s2) if h.is_primary), None)
        if not h1 or not h2 or h1.mapq < 20 or h2.mapq < 20:
            continue
        both += 1
        if h1.ctg != h2.ctg:
            diff += 1
        elif abs(h1.r_st - h2.r_st) > 10_000:
            far += 1
        elif abs(h1.r_st - h2.r_st) < 1_000:
            near += 1
    res = {
        "run": run,
        "reference": acc,
        "pairs": n,
        "mapped": both,
        "different_sequences": diff / max(both, 1),
        "over_10kb": far / max(both, 1),
        "under_1kb": near / max(both, 1),
    }
    print(res, flush=True)
    out.append(res)
df = pd.DataFrame(out)
old = W / "hic_validation.tsv"
if old.exists():
    df = pd.concat([pd.read_csv(old, sep="\t"), df]).drop_duplicates("run", keep="last")
df.to_csv(old, sep="\t", index=False)
