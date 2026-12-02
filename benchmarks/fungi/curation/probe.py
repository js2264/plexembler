"""Full metadata for every selected run; then the first bytes of each nanopore run
(chemistry: read headers, read qualities) and of each Hi-C run's first mates (the
ligation junctions: enzymes). -> work/meta.pkl, work/ont_probe.pkl, work/hic_probe.pkl

python3 probe.py [meta|ont|hic]...
"""

import math
import re
import statistics
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).parent))
import harvest_ena
import load

W = load.WORK
API = "https://www.ebi.ac.uk/ena/portal/api/search"


def get(url, start, end, tries=5):
    for attempt in range(tries):
        try:
            r = requests.get(
                url, headers={"Range": f"bytes={start}-{end}"}, timeout=(20, 120)
            )
            if r.status_code in (200, 206):
                return r.content
            if r.status_code == 404:
                return b""
        except requests.RequestException:
            pass
        time.sleep(3 * (attempt + 1))
    return b""


def records(gz: bytes):
    d = zlib.decompressobj(31)
    try:
        data = d.decompress(gz)
    except zlib.error:
        return []
    lines = data.split(b"\n")
    out = []
    for i in range(0, len(lines) - 4, 4):
        h, s, p, q = lines[i : i + 4]
        if not h.startswith(b"@") or not p.startswith(b"+") or len(s) != len(q):
            break
        out.append((h, s, q))
    return out


def meta():
    runs = pd.read_pickle(W / "selected_runs.pkl")
    old = (
        pd.read_pickle(W / "meta.pkl")
        if (W / "meta.pkl").exists()
        else pd.DataFrame(columns=["run_accession"])
    )
    acc = sorted(set(runs.run) - set(old.run_accession))
    out = []
    for i in range(0, len(acc), 150):
        chunk = acc[i : i + 150]
        q = " OR ".join(f'run_accession="{a}"' for a in chunk)
        for _attempt in range(5):
            try:
                r = requests.post(
                    API,
                    data={
                        "result": "read_run",
                        "query": q,
                        "fields": harvest_ena.FULL,
                        "limit": 0,
                        "format": "json",
                    },
                    timeout=(30, 300),
                )
                r.raise_for_status()
                out.extend(r.json())
                break
            except Exception as e:
                print("retry", i, e, flush=True)
                time.sleep(10)
    df = pd.DataFrame(out)
    for c in ["read_count", "base_count"]:
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df = pd.concat([old, df], ignore_index=True).drop_duplicates("run_accession")
    df.to_pickle(W / "meta.pkl")
    print(len(df), "runs' metadata;", len(acc) - len(df), "missing", flush=True)


def mean_q(q: bytes) -> float:
    if not q:
        return float("nan")
    err = sum(10 ** (-(c - 33) / 10) for c in q) / len(q)
    return -10 * math.log10(err)


MODEL = re.compile(
    rb"(dna_r\d+[.\d]*_e\d[.\d]*_\w+|r10\.4\.1|r9\.4\.1|R10\.4\.1|R9\.4\.1|FLO-\w+|"
    rb"basecall_model_version_id=\S+|model_version_id=\S+)"
)


def probe_ont(row):
    url = "https://" + row.fastq_ftp.split(";")[0]
    recs = records(get(url, 0, 1_048_575))
    if not recs:
        return {"run": row.run_accession, "reads_probed": 0}
    qs = [mean_q(q) for _, _, q in recs[:400]]
    distinct = len(set(b"".join(q for _, _, q in recs[:50])))
    models = set()
    for h, _, _ in recs[:50]:
        models |= {m.decode() for m in MODEL.findall(h)}
    return {
        "run": row.run_accession,
        "reads_probed": len(recs),
        "median_q": statistics.median(qs),
        "q_symbols": distinct,
        "header": recs[0][0][:200].decode(errors="replace"),
        "models": ";".join(sorted(models)),
    }


# Junctions: an enzyme's left end (site to the end of its overhang) + right end.
SITES = {
    "DpnII": ("GATC", 0),
    "HinfI": ("GANTC", 1),
    "DdeI": ("CTNAG", 1),
    "MseI": ("TTAA", 1),
    "HindIII": ("AAGCTT", 1),
    "NlaIII": ("CATG", 4),
    "Csp6I": ("GTAC", 1),
    "BglII": ("AGATCT", 1),
    "EcoRI": ("GAATTC", 1),
}


def junction(a, b):
    sa, ca = SITES[a]
    sb, cb = SITES[b]
    left = sa[: max(ca, len(sa) - ca)]
    right = sb[min(cb, len(sb) - cb) :]
    return (left + right).replace("N", "[ACGT]")


def shuffled(pattern):
    """A control: the junction's letters in another order, the same composition."""
    letters = re.findall(r"\[ACGT\]|[ACGT]", pattern)
    return "".join(letters[1:] + letters[:1])


def probe_hic(row):
    url = "https://" + row.fastq_ftp.split(";")[0]
    recs = records(get(url, 0, 4_194_303))
    if not recs:
        return {"run": row.run_accession, "reads_probed": 0}
    seqs = [s.decode() for _, s, _ in recs[:20000]]
    res = {
        "run": row.run_accession,
        "reads_probed": len(seqs),
        "read_len": statistics.median(len(s) for s in seqs),
    }
    for e in SITES:
        pat = re.compile(junction(e, e))
        ctl = re.compile(shuffled(junction(e, e)))
        hit = sum(1 for s in seqs if pat.search(s))
        bg = sum(1 for s in seqs if ctl.search(s))
        res[f"{e}"] = hit / len(seqs)
        res[f"{e}_ctl"] = bg / len(seqs)
    # Arima's mixed junctions: DpnII-HinfI and HinfI-DpnII.
    for a, b in (("DpnII", "HinfI"), ("HinfI", "DpnII")):
        pat = re.compile(junction(a, b))
        res[f"{a}-{b}"] = sum(1 for s in seqs if pat.search(s)) / len(seqs)
    return res


def run_probe(kind):
    m = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
    runs = pd.read_pickle(W / "selected_runs.pkl")
    if kind == "ont":
        # The first (largest) nanopore run of each species.
        acc = runs[runs.kind == "ont"].run.unique().tolist()  # every nanopore run taken
        fn = probe_ont
    else:
        acc = runs[runs.kind == "hic"].run.unique().tolist()
        fn = probe_hic
    done = (
        pd.read_pickle(W / f"{kind}_probe.pkl")
        if (W / f"{kind}_probe.pkl").exists()
        else pd.DataFrame(columns=["run"])
    )
    done = (
        done[done.get("reads_probed", pd.Series(dtype=float)).fillna(0) > 0]
        if len(done)
        else done
    )
    acc = [a for a in acc if a not in set(done.run)]
    rows = [
        m.loc[a].rename(a).to_frame().T.assign(run_accession=a).iloc[0]
        for a in acc
        if a in m.index
    ]
    with ThreadPoolExecutor(8) as ex:
        out = list(ex.map(fn, rows))
    df = pd.concat([done, pd.DataFrame(out)], ignore_index=True).drop_duplicates(
        "run", keep="last"
    )
    df.to_pickle(W / f"{kind}_probe.pkl")
    print(kind, len(df), "probed", flush=True)


if __name__ == "__main__":
    for step in sys.argv[1:] or ["meta", "ont", "hic"]:
        meta() if step == "meta" else run_probe(step)
