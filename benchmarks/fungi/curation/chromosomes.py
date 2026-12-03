"""Each selected species' nuclear chromosomes, from NCBI's assembly reports: the
chromosome-level assemblies of the species (the reads' own BioProject first, then
the reference and the newest, three at most). -> work/chromosomes.pkl
"""

import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
sel = pd.read_pickle(W / "selection.pkl")
asm = pd.read_pickle(W / "assemblies.pkl")
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
runs = pd.read_pickle(W / "selected_runs.pkl")

# The studies of each species' selected runs: their assemblies are the data's own.
own_studies = (
    runs.assign(study=runs.run.map(meta.study_accession))
    .groupby("species_taxid")
    .study.agg(set)
)


def report(a):
    base = a.ftp_path.rstrip("/").split("/")[-1]
    url = f"{a.ftp_path}/{base}_assembly_report.txt"
    for attempt in range(5):
        try:
            r = requests.get(url, timeout=(20, 120))
            if r.status_code == 200:
                break
        except requests.RequestException:
            pass
        time.sleep(3 * (attempt + 1))
    else:
        return a.assembly_accession, None, None, None
    chrom = mito = 0
    lengths, total = [], 0
    for line in r.text.splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        n = int(f[8]) if f[8].isdigit() else 0
        total += n
        if f[1] != "assembled-molecule":
            continue
        loc = f[3].lower()
        if "mitochond" in loc or "plasmid" in loc or "chloroplast" in loc:
            mito += 1
            total -= n
        else:
            chrom += 1
            lengths.append(n)
    return a.assembly_accession, chrom, mito, (sum(lengths) / total) if total else 0


todo, plan = [], {}
for _, s in sel.iterrows():
    a = asm[(asm.species_taxid == s.species_taxid) & (asm.level_rank <= 1)]
    if not len(a):
        continue
    own = a[a.bioproject.isin(own_studies.get(s.species_taxid, set()))]
    rest = a[~a.index.isin(own.index)].sort_values(
        ["cat_rank", "seq_rel_date"], ascending=[True, False]
    )
    pick = pd.concat([own.head(1), rest.head(3 - len(own.head(1)))])
    plan[s.species_taxid] = list(pick.assembly_accession)
    todo.extend(pick.itertuples())
todo = list({a.assembly_accession: a for a in todo}.values())
print(len(todo), "assembly reports for", len(plan), "species", flush=True)
with ThreadPoolExecutor(6) as ex:
    res = {acc: (c, m, mn) for acc, c, m, mn in ex.map(report, todo)}
rows = []
for sp, accs in plan.items():
    # An assembly counts when 90 % of its nuclear length is in its chromosomes:
    # the reads' own first, then the reference, then the most common count.
    whole = [a for a in accs if res.get(a) and res[a][0] and res[a][2] >= 0.9]
    counts = [res[a][0] for a in whole]
    n = counts[0] if counts else None
    rows.append(
        {
            "species_taxid": sp,
            "chrom_assemblies": ";".join(accs),
            "chrom_counts": ";".join(
                f"{res[a][0]}({res[a][2]:.0%})"
                for a in accs
                if res.get(a) and res[a][0] is not None
            ),
            "n_chromosomes": n,
            "n_source": whole[0] if whole else "",
            "chrom_varies": len(set(counts)) > 1,
            "has_mito": any(res[a][1] for a in accs if res.get(a)),
        }
    )
df = pd.DataFrame(rows)
df.to_pickle(W / "chromosomes.pkl")
print(
    len(df),
    "species with a chromosome count;",
    df.chrom_varies.sum(),
    "vary between assemblies",
)
