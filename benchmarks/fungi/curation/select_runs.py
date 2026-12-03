"""One isolate per species, and its runs: nanopore, Hi-C, WGS, RNA-seq.

-> work/selection.pkl (one row per species), work/selected_runs.pkl (one row per run).
A species makes the list with nanopore reads and Hi-C or WGS pairs of its own species.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
ont = pd.read_pickle(W / "ont.pkl")
hic = pd.read_pickle(W / "hic.pkl")
wgs = pd.read_pickle(W / "wgs.pkl")
rna = pd.read_pickle(W / "rna.pkl")
facts = pd.read_pickle(W / "facts.pkl").set_index("species_taxid")
# A Hi-C run labelled WGS is no WGS run: never polish with one.
wgs = wgs[
    ~wgs.run_accession.isin(
        set(hic.run_accession) | load.blacklist("hic") | load.blacklist("wgs")
    )
]
rna = rna[~rna.run_accession.isin(load.blacklist("rna"))]

MIN_ONT_X, MIN_WGS_X, MIN_HIC_PAIRS, MIN_RNA_PAIRS = 15, 8, 300_000, 1_000_000
ONT_TARGET_X, WGS_TARGET_X, RNA_TARGET_PAIRS = 60, 40, 3_000_000


def hic_target(size):
    """Hi-C pairs to take: 2M, or 150k pairs per Mb, up to 30M."""
    return int(min(30e6, max(2e6, 0.15 * (size or 12e6))))


def names_of(df):
    """Each run's strain names, normalized: strain, isolate."""
    out = []
    for s, i in zip(df.strain.fillna(""), df.isolate.fillna(""), strict=True):
        out.append(
            {
                n
                for n in (load.norm(s), load.norm(i))
                if len(n) >= 2
                and n
                not in {
                    "na",
                    "none",
                    "missing",
                    "notapplicable",
                    "notcollected",
                    "unknown",
                }
            }
        )
    return out


for df in (ont, hic, wgs, rna):
    df["names"] = names_of(df)
    df["year"] = pd.to_numeric(df.first_public.str[:4], errors="coerce")

by = {
    k: dict(tuple(d.groupby("species_taxid")))
    for k, d in {"ont": ont, "hic": hic, "wgs": wgs, "rna": rna}.items()
}


def match_level(cand, sample, studies, strains, single_sample_studies):
    """How a run relates to the isolate: 4 same BioSample, 3 same study (same strain or
    the study's only isolate), 2 same strain name, 1 the species only."""
    lv = np.ones(len(cand), dtype=int)
    same_name = cand.names.map(lambda n: bool(n & strains))
    no_name = cand.names.map(lambda n: not n)
    in_study = cand.study_accession.isin(studies)
    lv = np.where(same_name, 2, lv)
    lv = np.where(
        in_study
        & (same_name | (no_name & cand.study_accession.isin(single_sample_studies))),
        3,
        lv,
    )
    lv = np.where(cand.sample_accession == sample, 4, lv)
    return pd.Series(lv, index=cand.index)


LEVEL_NAME = {4: "same BioSample", 3: "same study", 2: "same strain", 1: "other strain"}


def pick(cand, level, key_cols, target, unit):
    """Runs of the best level, best first, until the target; returns (runs, level, total)."""
    if cand is None or not len(cand):
        return [], 0, 0
    cand = cand.assign(level=level)
    best = cand.level.max()
    c = cand[cand.level == best].sort_values(key_cols, ascending=False)
    # Prefer one run reaching the target; else the largest runs of one study.
    big = c[c[unit] >= target]
    if len(big):
        return [big.iloc[0]], best, big.iloc[0][unit]
    study = c.iloc[0].study_accession
    c = c[c.study_accession == study]
    chosen, total = [], 0
    for _, r in c.iterrows():
        chosen.append(r)
        total += r[unit]
        if total >= target or len(chosen) >= 8:
            break
    return chosen, best, total


rows, runs = [], []
for sp, o in by["ont"].items():
    if sp not in facts.index:
        continue
    f = facts.loc[sp]
    name = f.species
    hic_c, wgs_c, rna_c = by["hic"].get(sp), by["wgs"].get(sp), by["rna"].get(sp)
    if (hic_c is None or not len(hic_c)) and (wgs_c is None or not len(wgs_c)):
        continue
    size = f.genome_size if pd.notna(f.genome_size) else np.nan
    isolates = []
    studies_samples = o.groupby("study_accession").sample_accession.nunique()
    for sample, g in o.groupby("sample_accession"):
        bases = g.base_count.sum()
        cov = bases / size if size == size else np.nan
        strains = set().union(*g.names)
        studies = set(g.study_accession)
        single = {s for s in studies if studies_samples.get(s, 0) == 1}
        iso = {
            "sample": sample,
            "g": g,
            "bases": bases,
            "cov": cov,
            "strains": strains,
            "studies": studies,
            "single": single,
        }
        score = min(cov if cov == cov else 20, ONT_TARGET_X) / ONT_TARGET_X * 3
        score += min(g.mean_len.mean(), 20000) / 20000
        score += 0.5 if g.year.max() >= 2023 else 0
        # The strain of the species' reference assembly: the genome to measure against.
        ref = load.norm(str(f.get("ref_strain", "")).split("=")[-1])
        if len(ref) >= 2 and ref in strains:
            score += 1.5
            iso["ref_strain"] = True
        for kind, cand, weight in (
            ("hic", hic_c, 1.2),
            ("wgs", wgs_c, 1.0),
            ("rna", rna_c, 0.4),
        ):
            if cand is None or not len(cand):
                iso[kind + "_lv"] = 0
                continue
            lv = match_level(cand, sample, studies, strains, single)
            iso[kind + "_lv"] = lv
            score += weight * lv.max()
        iso["score"] = score
        isolates.append(iso)
    if not isolates:
        continue
    iso = max(isolates, key=lambda i: i["score"])
    g = iso["g"].sort_values("base_count", ascending=False)
    flags = []
    if iso["cov"] == iso["cov"] and iso["cov"] < MIN_ONT_X:
        continue  # too few nanopore reads for an assembly
    if iso["cov"] != iso["cov"]:
        flags.append("genome size unknown")
    # Nanopore runs: the largest first, to the target.
    target_bases = ONT_TARGET_X * size if size == size else g.base_count.sum()
    total = 0
    for _, r in g.iterrows():
        runs.append(
            {
                "species_taxid": sp,
                "kind": "ont",
                "run": r.run_accession,
                "level": 4,
                "take": min(r.base_count, max(target_bases - total, 0)),
                "unit": "bases",
                "row": r,
            }
        )
        total += r.base_count
        if total >= target_bases:
            break
    rec = {
        "species_taxid": sp,
        "species": name,
        "sample": iso["sample"],
        "ont_bases": iso["bases"],
        "ont_cov": iso["cov"],
        "ont_runs": len(g),
        "ont_mean_len": g.mean_len.mean(),
        "ont_year": int(g.year.max()),
        "ont_model": ",".join(sorted(set(g.instrument_model))),
        "ont_study": ",".join(sorted(iso["studies"])),
        "strain": ",".join(
            sorted(set(g.strain.fillna("")) | set(g.isolate.fillna("")) - {""})
        ),
        "isolates_with_ont": len(isolates),
        "genome_size": size,
        "flags": flags,
        "is_ref_strain": bool(iso.get("ref_strain")),
    }
    if g.year.max() < 2017:
        flags.append("nanopore reads before 2017 (R7/early R9)")
    for kind, cand, unit, target, minimum in (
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
        lv = iso.get(kind + "_lv")
        if cand is None or not len(cand) or isinstance(lv, int):
            rec[kind] = ""
            continue
        cand = cand[cand[unit] > 0]
        lv = lv.loc[cand.index]
        if kind == "hic":
            cand = cand.assign(std=(cand.library_strategy == "Hi-C").astype(int))
            chosen, level, total = pick(cand, lv, ["std", "year", unit], target, unit)
        elif kind == "rna":
            cand = cand.assign(rlen=cand.base_count / cand.read_count / 2)
            cand = cand[cand.rlen >= 50]
            lv = lv.loc[cand.index]
            if not len(cand):
                rec[kind] = ""
                continue
            # Two replicates: two runs of one study, of the best level.
            c = cand.assign(level=lv)
            best = c.level.max()
            c = c[(c.level == best) & (c.read_count >= MIN_RNA_PAIRS)]
            if not len(c):
                rec[kind] = ""
                continue
            st = c.groupby("study_accession").agg(
                n=("run_accession", "size"), year=("year", "max")
            )
            st = st.sort_values(["n", "year"], ascending=False)
            study = st.index[0]
            c = c[c.study_accession == study].sort_values("run_accession").head(2)
            chosen, level, total = (
                [r for _, r in c.iterrows()],
                best,
                c.read_count.sum(),
            )
        else:
            chosen, level, total = pick(cand, lv, ["year", unit], target, unit)
        if not chosen or total < minimum:
            rec[kind] = ""
            if chosen:
                flags.append(f"{kind} too small ({total:.3g} {unit})")
            continue
        rec[kind] = LEVEL_NAME[level]
        rec[kind + "_study"] = ",".join(sorted({r.study_accession for r in chosen}))
        rec[kind + "_total"] = total
        left = target
        for r in chosen:
            take = r[unit] if kind == "rna" else min(r[unit], max(left, 0))
            if kind == "rna":
                take = min(r[unit], RNA_TARGET_PAIRS)
            runs.append(
                {
                    "species_taxid": sp,
                    "kind": kind,
                    "run": r.run_accession,
                    "level": level,
                    "take": take,
                    "unit": "pairs" if unit == "read_count" else "bases",
                    "row": r,
                }
            )
            left -= r[unit]
    if not rec["hic"] and not rec["wgs"]:
        continue
    if rec["wgs"] == "other strain":
        flags.append("WGS from another strain: it polishes with that strain's variants")
    rows.append(rec)

sel = pd.DataFrame(rows)
sel.to_pickle(W / "selection.pkl")
pd.DataFrame(runs).to_pickle(W / "selected_runs.pkl")
print(len(sel), "species selected")
print(
    "Hi-C:",
    (sel.hic != "").sum(),
    " WGS:",
    (sel.wgs != "").sum(),
    " RNA:",
    (sel.rna != "").sum(),
)
print(pd.crosstab(sel.hic != "", [sel.wgs != "", sel.rna != ""]))
for k in ("hic", "wgs", "rna"):
    print(k, sel[k].value_counts().to_dict())
print(sel.ont_cov.describe())
