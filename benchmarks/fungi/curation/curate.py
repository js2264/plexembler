"""The curated list: two groups of species, one isolate each.

A  nanopore reads and Hi-C and/or WGS pairs from one BioSample: the isolate's own
   data only. RNA-seq optional: the same BioSample, else the same study or strain.
B  no assembly of the species in NCBI at all: nanopore reads and Hi-C and/or WGS
   pairs of the species, from any strain (each mismatch flagged); RNA-seq optional.

A species of both is in A, and marked B too. -> work/selection.pkl,
work/selected_runs.pkl (the broad selection kept as *_broad.pkl).
"""

import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
for name in ("selection", "selected_runs"):
    if (W / f"{name}.pkl").exists() and not (W / f"{name}_broad.pkl").exists():
        shutil.copy(W / f"{name}.pkl", W / f"{name}_broad.pkl")

ont = pd.read_pickle(W / "ont.pkl")
hic = pd.read_pickle(W / "hic.pkl")
wgs = pd.read_pickle(W / "wgs.pkl")
rna = pd.read_pickle(W / "rna.pkl")
facts = pd.read_pickle(W / "facts.pkl").set_index("species_taxid")
ont = ont[~ont.run_accession.isin(load.blacklist("ont"))]
hic = hic[~hic.run_accession.isin(load.blacklist("hic"))]
wgs = wgs[
    ~wgs.run_accession.isin(
        set(hic.run_accession) | load.blacklist("hic") | load.blacklist("wgs")
    )
]
rna = rna[~rna.run_accession.isin(load.blacklist("rna"))]

# Every assembly NCBI holds for a species, partial ones included: B is "none at all".
nodes, ranked, merged = load.taxonomy()
summary = pd.read_csv(
    load.NCBI / "assembly_summary_fungi.txt", sep="\t", skiprows=1, dtype=str
)
summary.columns = [c.lstrip("#") for c in summary.columns]
with_assembly = set(summary.species_taxid.map(lambda t: merged.get(t, t)))
with_assembly |= {load.species_cached(t) for t in set(summary.taxid)}

MIN_ONT_X, MIN_WGS_X, MIN_HIC_PAIRS, MIN_RNA_PAIRS = 15, 8, 300_000, 1_000_000
ONT_TARGET_X, WGS_TARGET_X, RNA_TARGET_PAIRS = 60, 40, 3_000_000
LEVEL_NAME = {4: "same BioSample", 3: "same study", 2: "same strain", 1: "other strain"}
BAD_NAMES = {
    "na",
    "none",
    "missing",
    "notapplicable",
    "notcollected",
    "unknown",
    "notprovided",
}


def hic_target(size):
    """Hi-C pairs to take: 2M, or 150k pairs per Mb, up to 30M."""
    return int(min(30e6, max(2e6, 0.15 * (size if size == size else 12e6))))


def names_of(df):
    out = []
    for s, i in zip(df.strain.fillna(""), df.isolate.fillna(""), strict=True):
        out.append(
            {
                n
                for n in (load.norm(s), load.norm(i))
                if len(n) >= 2 and n not in BAD_NAMES
            }
        )
    return out


for df in (ont, hic, wgs, rna):
    df["names"] = names_of(df)
    df["year"] = pd.to_numeric(df.first_public.str[:4], errors="coerce")
rna = rna[
    (rna.base_count / rna.read_count / 2 >= 50) & (rna.read_count >= MIN_RNA_PAIRS)
]

by = {
    k: dict(tuple(d.groupby("species_taxid")))
    for k, d in {"ont": ont, "hic": hic, "wgs": wgs, "rna": rna}.items()
}


def level(cand, sample, studies, strains, single):
    lv = np.ones(len(cand), dtype=int)
    same_name = cand.names.map(lambda n: bool(n & strains))
    no_name = cand.names.map(lambda n: not n)
    in_study = cand.study_accession.isin(studies)
    lv = np.where(same_name, 2, lv)
    lv = np.where(
        in_study & (same_name | (no_name & cand.study_accession.isin(single))), 3, lv
    )
    lv = np.where(cand.sample_accession == sample, 4, lv)
    return pd.Series(lv, index=cand.index)


def take_runs(c, unit, target, prefer=("year",)):
    """Runs, best first, to the target: one run that reaches it, else one study's largest."""
    c = c.sort_values([*prefer, unit], ascending=False)
    big = c[c[unit] >= target]
    if len(big):
        return [big.iloc[0]]
    c = c[c.study_accession == c.iloc[0].study_accession]
    chosen, total = [], 0
    for _, r in c.iterrows():
        chosen.append(r)
        total += r[unit]
        if total >= target or len(chosen) >= 8:
            break
    return chosen


def rna_pick(c):
    """Two replicates: two runs of one study, the most runs and the newest first."""
    st = c.groupby("study_accession").agg(
        n=("run_accession", "size"), year=("year", "max")
    )
    study = st.sort_values(["n", "year"], ascending=False).index[0]
    return [
        r
        for _, r in c[c.study_accession == study]
        .sort_values("run_accession")
        .head(2)
        .iterrows()
    ]


rows, runs = [], []
for sp, o in by["ont"].items():
    if sp not in facts.index:
        continue
    f = facts.loc[sp]
    size = f.genome_size if pd.notna(f.genome_size) else np.nan
    no_asm = sp not in with_assembly
    hic_c, wgs_c, rna_c = (
        by[k].get(sp, pd.DataFrame(columns=[*ont.columns.tolist(), "names", "year"]))
        for k in ("hic", "wgs", "rna")
    )
    if not len(hic_c) and not len(wgs_c):
        continue
    ref = load.norm(str(f.get("ref_strain", "")).split("=")[-1])
    single_of = o.groupby("study_accession").sample_accession.nunique()
    best, best_score = None, -1
    for sample, g in o.groupby("sample_accession"):
        bases = g.base_count.sum()
        cov = bases / size if size == size else np.nan
        if cov == cov and cov < MIN_ONT_X:
            continue
        strains = set().union(*g.names)
        studies = set(g.study_accession)
        single = {s for s in studies if single_of.get(s, 0) == 1}
        h_same = hic_c[hic_c.sample_accession == sample]
        w_same = wgs_c[wgs_c.sample_accession == sample]
        h_ok = h_same.read_count.sum() >= MIN_HIC_PAIRS
        w_ok = w_same.base_count.sum() >= MIN_WGS_X * (size if size == size else 1e7)
        group = "A" if (h_ok or w_ok) else ("B" if no_asm else "")
        if not group:
            continue
        lv = {
            k: level(c, sample, studies, strains, single)
            if len(c)
            else pd.Series(dtype=int)
            for k, c in (("hic", hic_c), ("wgs", wgs_c), ("rna", rna_c))
        }
        score = (10 if group == "A" else 0) + 3 * h_ok + 2 * w_ok
        score += min(cov if cov == cov else 20, ONT_TARGET_X) / ONT_TARGET_X * 2
        score += min(g.mean_len.mean(), 20000) / 20000 + (
            0.3 if g.year.max() >= 2023 else 0
        )
        score += {4: 1, 3: 0.8, 2: 0.6}.get(lv["rna"].max() if len(lv["rna"]) else 0, 0)
        if group == "B":
            score += 1.2 * (lv["hic"].max() if len(lv["hic"]) else 0) + (
                lv["wgs"].max() if len(lv["wgs"]) else 0
            )
        if len(ref) >= 2 and ref in strains:
            score += 1
        if score > best_score:
            best, best_score = (
                dict(
                    sample=sample,
                    g=g,
                    cov=cov,
                    group=group,
                    lv=lv,
                    h_ok=h_ok,
                    w_ok=w_ok,
                    strains=strains,
                    studies=studies,
                    is_ref=len(ref) >= 2 and ref in strains,
                ),
                score,
            )
    if best is None:
        continue
    g = best["g"].sort_values("base_count", ascending=False)
    flags = []
    if best["cov"] != best["cov"]:
        flags.append("genome size unknown: the nanopore depth is not known")
    if g.year.max() < 2017:
        flags.append("nanopore reads before 2017 (R7 or early R9)")
    rec = {
        "species_taxid": sp,
        "species": f.species,
        "group": best["group"] + ("+B" if best["group"] == "A" and no_asm else ""),
        "no_ncbi_assembly": no_asm,
        "sample": best["sample"],
        "ont_bases": g.base_count.sum(),
        "ont_cov": best["cov"],
        "ont_runs": len(g),
        "ont_mean_len": g.mean_len.mean(),
        "ont_year": int(g.year.max()),
        "ont_model": ",".join(sorted(set(g.instrument_model))),
        "ont_study": ",".join(sorted(best["studies"])),
        "strain": ",".join(
            sorted((set(g.strain.fillna("")) | set(g.isolate.fillna(""))) - {""})
        ),
        "isolates_with_ont": o.sample_accession.nunique(),
        "genome_size": size,
        "flags": flags,
        "is_ref_strain": best["is_ref"],
    }
    target = ONT_TARGET_X * size if size == size else g.base_count.sum()
    total = 0
    for _, r in g.iterrows():
        runs.append(
            {
                "species_taxid": sp,
                "kind": "ont",
                "run": r.run_accession,
                "level": 4,
                "take": min(r.base_count, max(target - total, 0)),
                "unit": "bases",
                "row": r,
            }
        )
        total += r.base_count
        if total >= target:
            break
    for kind, cand, unit, tgt, minimum in (
        ("hic", hic_c, "read_count", hic_target(size), MIN_HIC_PAIRS),
        (
            "wgs",
            wgs_c,
            "base_count",
            WGS_TARGET_X * size if size == size else 4e8,
            MIN_WGS_X * (size if size == size else 1e7),
        ),
        ("rna", rna_c, "read_count", RNA_TARGET_PAIRS, MIN_RNA_PAIRS),
    ):
        rec[kind] = ""
        lv = best["lv"][kind]
        if not len(cand) or not len(lv):
            continue
        c = cand.assign(level=lv)
        c = c[c[unit] > 0]
        if best["group"] == "A":
            # The isolate's own genome data only; RNA-seq of its BioSample, study or strain.
            c = c[c.level == 4] if kind != "rna" else c[c.level >= 2]
        if not len(c):
            continue
        top = c.level.max()
        c = c[c.level == top]
        if kind == "hic":
            c = c.assign(std=(c.library_strategy == "Hi-C").astype(int))
            chosen = take_runs(c, unit, tgt, prefer=("std", "year"))
        elif kind == "rna":
            chosen = rna_pick(c)
        else:
            chosen = take_runs(c, unit, tgt)
        got = sum(r[unit] for r in chosen)
        if got < minimum and kind != "rna":
            flags.append(
                f"{kind}: {got:.3g} {'pairs' if unit == 'read_count' else 'bases'}, too few"
            )
            continue
        rec[kind] = LEVEL_NAME[top]
        rec[kind + "_study"] = ",".join(sorted({r.study_accession for r in chosen}))
        rec[kind + "_total"] = got
        left = tgt
        for r in chosen:
            take = (
                min(r[unit], RNA_TARGET_PAIRS)
                if kind == "rna"
                else min(r[unit], max(left, 0))
            )
            runs.append(
                {
                    "species_taxid": sp,
                    "kind": kind,
                    "run": r.run_accession,
                    "level": top,
                    "take": take,
                    "unit": "pairs" if unit == "read_count" else "bases",
                    "row": r,
                }
            )
            left -= r[unit]
        if top < 4 and kind != "rna":
            flags.append(
                f"{kind} from {'another strain' if top == 1 else LEVEL_NAME[top]}"
                + (
                    ": it polishes with that strain's variants"
                    if kind == "wgs" and top == 1
                    else ""
                )
            )
    if not rec["hic"] and not rec["wgs"]:
        runs = [r for r in runs if r["species_taxid"] != sp]
        continue
    rows.append(rec)

sel = pd.DataFrame(rows)
sel.to_pickle(W / "selection.pkl")
pd.DataFrame(runs).to_pickle(W / "selected_runs.pkl")
print(len(sel), "species:", sel.group.value_counts().to_dict())
print(
    "Hi-C:",
    (sel.hic != "").sum(),
    " WGS:",
    (sel.wgs != "").sum(),
    " RNA:",
    (sel.rna != "").sum(),
)
print(pd.crosstab(sel.group, [sel.hic != "", sel.wgs != "", sel.rna != ""]))
for k in ("hic", "wgs", "rna"):
    print(k, sel.groupby("group")[k].value_counts().to_dict())
