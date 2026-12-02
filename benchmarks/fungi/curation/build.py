"""The curated list, its pools, and everything to run them: per species, its ID,
chemistry, Hi-C enzymes, chromosomes, ploidy, AUGUSTUS model, reference and
papers; pools of distant species; samplesheets, the download manifest, configs.

python3 curation/build.py  ->  fungi/{catalog.tsv,runs.tsv,excluded.tsv,pools/*,...}
"""

import math
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import load

W = load.WORK
OUT = W.parent if W.parent.name == "fungi" else W.parent / "fungi"
(OUT / "pools").mkdir(parents=True, exist_ok=True)

sel = pd.read_pickle(W / "selection.pkl")
runs = pd.read_pickle(W / "selected_runs.pkl")
meta = pd.read_pickle(W / "meta.pkl").set_index("run_accession")
facts = pd.read_pickle(W / "facts.pkl").set_index("species_taxid")
chrom = pd.read_pickle(W / "chromosomes.pkl").set_index("species_taxid")
ont_probe = (
    pd.read_pickle(W / "ont_probe.pkl")
    .drop_duplicates("run", keep="last")
    .set_index("run")
)
hic_probe = (
    pd.read_pickle(W / "hic_probe.pkl")
    .drop_duplicates("run", keep="last")
    .set_index("run")
)
hic_valid = pd.read_csv(W / "hic_validation.tsv", sep="\t").set_index("run")
asm = pd.read_pickle(W / "assemblies.pkl")
nodes, ranked, merged = load.taxonomy()
names = (
    pd.read_csv(
        load.NCBI / "fungi_names.tsv",
        sep="\t",
        header=None,
        dtype=str,
        names=["tax_id", "name"],
    )
    .drop_duplicates("name")
    .set_index("name")
    .tax_id
)

sel = sel.join(
    facts[
        [
            "genus",
            "family",
            "order",
            "class",
            "phylum",
            "genetic_code",
            "busco_lineage",
            "size_source",
            "ref_accession",
            "ref_level",
            "ref_strain",
            "n_assemblies",
        ]
    ],
    on="species_taxid",
)
runs = runs.assign(
    study=runs.run.map(meta.study_accession), sample=runs.run.map(meta.sample_accession)
)

# ---------------------------------------------------------------- species IDs
used = set()


def make_id(name: str) -> str:
    clean = re.sub(r"[\[\]'\"()]", "", name).replace("nom. inval.", "").strip()
    parts = clean.split()
    genus, epithet = parts[0], (parts[1] if len(parts) > 1 else "sp.")
    if epithet in ("sp.", "cf.", "aff.") or epithet.endswith("."):
        tag = re.sub(r"[^A-Za-z0-9]", "", "".join(parts[2:]))[:8] or "x"
        options = [
            genus[:4].capitalize() + "Sp" + tag,
            genus[:5].capitalize() + "Sp" + tag,
        ]
    else:
        epithet = re.sub(r"[^a-z]", "", epithet.lower())
        options = [
            genus[0].upper() + epithet[:3],
            genus[:2].capitalize() + epithet[:3],
            genus[:3].capitalize() + epithet[:4],
            genus[:4].capitalize() + epithet[:5],
            genus[:5].capitalize() + epithet[:6],
        ]
    for o in options + [options[-1] + str(i) for i in range(2, 9)]:
        o = re.sub(r"[^A-Za-z0-9-]", "", o)
        if o and o[0].isalpha() and o.lower() not in used:
            used.add(o.lower())
            return o
    raise ValueError(name)


sel = sel.sort_values(["phylum", "class", "genus", "species"]).reset_index(drop=True)
# Hybrids last: the plain species take the short IDs (Scer is S. cerevisiae's).
late = sel.species.str.contains(r" x |/|hybrid|fusant", regex=True)
for i in list(sel.index[~late]) + list(sel.index[late]):
    sel.loc[i, "id"] = make_id(sel.loc[i, "species"])

# ---------------------------------------------------------------- chemistry
PACBIO = re.compile(r"^@\S+ m\d{5}\w*_\d{6}_\d{6}")


def chemistry(sp):
    r = runs[(runs.species_taxid == sp) & (runs.kind == "ont")].run.iloc[0]
    p = ont_probe.loc[r] if r in ont_probe.index else None
    year = int(str(meta.loc[r, "first_public"])[:4])
    if p is None or not p.reads_probed:
        return "NA", "not probed", None
    models = str(p.get("models") or "")
    q = float(p.median_q)
    if "r10" in models.lower():
        return "r10", f"basecaller model in the read names ({models.split(';')[0]})", q
    if "r9" in models.lower():
        return "r9", f"basecaller model in the read names ({models.split(';')[0]})", q
    if p.q_symbols <= 3:
        return (
            "r9",
            f"no base qualities (every base Q{q:.0f}): R9 assumed, which runs Flye's --nano-raw",
            q,
        )
    if "Basecall_2D" in str(p.header):
        return "r9", "2D reads (R7.3 or R9 2D, 2015-2017)", q
    if year < 2022:
        return "r9", f"released {year}, before R10.4.1; median read Q{q:.1f}", q
    if q >= 15:
        return "r10", f"median read Q{q:.1f}", q
    if q < 13:
        return "r9", f"median read Q{q:.1f}", q
    return (
        "NA",
        f"median read Q{q:.1f}: R9.4.1 SUP or R10.4.1 fast/HAC; the pipeline decides (Q15 and above is r10)",
        q,
    )


# ---------------------------------------------------------------- Hi-C enzymes
MSE_BY_TEXT = re.compile(r"mse", re.I)
OMNI = re.compile(r"omni-?c|micro-?c", re.I)


def enzymes_of(run):
    """A Hi-C run's enzymes, from its ligation junctions, its metadata, its mapping."""
    x = meta.loc[run]
    text = " ".join(
        str(x[c])
        for c in ["library_name", "experiment_title", "library_construction_protocol"]
    )
    p = hic_probe.loc[run]
    v = hic_valid.loc[run] if run in hic_valid.index else None
    longrange = None if v is None else float(v.different_sequences + v.over_10kb)
    L = float(p.read_len)
    gatc, mixed = float(p.DpnII), float(p["DpnII-HinfI"])
    bg_mixed = (L - 7) / 4**7 + gatc / 64
    note = f"GATCGATC in {gatc:.1%} of reads, GATCANTC {mixed:.1%}"
    if longrange is not None:
        note += f"; {longrange:.0%} of mapped pairs far apart or on two sequences"
    if OMNI.search(text):
        return "none", "Omni-C or Micro-C (its metadata); " + note
    if MSE_BY_TEXT.search(text) and "HiC" in text.replace("-", ""):
        return "MseI", "MseI (its metadata); " + note
    if gatc >= max(0.01, 5 * (L - 7) / 4**8):
        if (
            mixed / gatc >= 0.25 and mixed >= 2.5 * bg_mixed
        ) or "arima" in text.lower():
            return "DpnII,HinfI", "Arima's two enzymes: " + note
        return "DpnII", "^GATC (DpnII, MboI or Sau3AI): " + note
    mse, mse_ctl = float(p.MseI), float(p.MseI_ctl)
    if mse >= 1.8 * mse_ctl and mse >= 0.08:
        return (
            "MseI",
            f"TTATAA junctions in {mse:.0%} of reads ({mse / mse_ctl:.1f}x a shuffled motif); "
            + note,
        )
    return "none", "no junction of a known enzyme; " + note


# ---------------------------------------------------------------- AUGUSTUS models
AUGUSTUS = {
    "aspergillus_fumigatus": ["Aspergillus fumigatus"],
    "aspergillus_nidulans": ["Aspergillus nidulans"],
    "aspergillus_oryzae": ["Aspergillus oryzae"],
    "aspergillus_terreus": ["Aspergillus terreus"],
    "botrytis_cinerea": ["Botrytis cinerea"],
    "candida_albicans": ["Candida albicans"],
    "candida_guilliermondii": ["Meyerozyma guilliermondii"],
    "candida_tropicalis": ["Candida tropicalis"],
    "chaetomium_globosum": ["Chaetomium globosum"],
    "coccidioides_immitis": ["Coccidioides immitis"],
    "conidiobolus_coronatus": ["Conidiobolus coronatus"],
    "coprinus_cinereus": ["Coprinopsis cinerea"],
    "cryptococcus_neoformans_neoformans_B": ["Cryptococcus neoformans"],
    "debaryomyces_hansenii": ["Debaryomyces hansenii"],
    "encephalitozoon_cuniculi_GB": ["Encephalitozoon cuniculi"],
    "eremothecium_gossypii": ["Eremothecium gossypii"],
    "fusarium_graminearum": ["Fusarium graminearum"],
    "histoplasma_capsulatum": ["Histoplasma capsulatum"],
    "kluyveromyces_lactis": ["Kluyveromyces lactis"],
    "laccaria_bicolor": ["Laccaria bicolor"],
    "lodderomyces_elongisporus": ["Lodderomyces elongisporus"],
    "magnaporthe_grisea": ["Pyricularia grisea"],
    "neurospora_crassa": ["Neurospora crassa"],
    "phanerochaete_chrysosporium": [
        "Phanerodontia chrysosporium",
        "Phanerochaete chrysosporium",
    ],
    "pichia_stipitis": ["Scheffersomyces stipitis"],
    "pneumocystis": ["Pneumocystis jirovecii"],
    "rhizopus_oryzae": ["Rhizopus arrhizus", "Rhizopus oryzae"],
    "saccharomyces_cerevisiae_S288C": ["Saccharomyces cerevisiae"],
    "schizosaccharomyces_pombe": ["Schizosaccharomyces pombe"],
    "ustilago_maydis": ["Mycosarcoma maydis", "Ustilago maydis"],
    "verticillium_longisporum1": ["Verticillium longisporum"],
    "yarrowia_lipolytica": ["Yarrowia lipolytica"],
}
model_lineage = {}
for model, candidates in AUGUSTUS.items():
    for n in candidates:
        if n in names.index:
            model_lineage[model] = load.ancestors(names[n])
            break
    else:
        print("AUGUSTUS model without a taxon:", model)


def augustus_model(sp):
    mine = load.ancestors(sp)
    depth = {t: len(mine) - i for i, t in enumerate(mine)}  # deeper = larger
    best, best_d = "saccharomyces_cerevisiae_S288C", -1
    for model, lin in model_lineage.items():
        common = next((t for t in lin if t in depth), None)
        d = depth.get(common, 0)
        if d > best_d:
            best, best_d = model, d
    lca = ranked.loc[mine[len(mine) - best_d]] if best_d > 0 else None
    return best, (lca["name"] if lca is not None else "")


# ---------------------------------------------------------------- the rest of a species
DIPLOID = {
    "Candida albicans",
    "Candida tropicalis",
    "Candida dubliniensis",
    "Candida parapsilosis",
    "Lodderomyces orthopsilosis",
    "Lodderomyces metapsilosis",
}
HYBRID = re.compile(r" x |hybrid|fusant", re.I)
NOT_A_SPECIES = {
    "fungal sp. R64": "a synthetic Saccharomyces cerevisiae strain (SCRaMbLE) labelled fungal sp."
}
HYBRID_NAMES = {"Saccharomyces pastorianus", "Saccharomyces bayanus"}
DONE = {
    "Saccharomyces cerevisiae",
    "Schizosaccharomyces pombe",
}  # the yeast pool of docs/real-runs.md
HOST = {
    "Microsporidia": "an intracellular parasite: its reads likely hold its host's DNA",
    "Entomophthoromycota": "an insect pathogen: its reads may hold its host's DNA",
    "Pneumocystis": "an obligate lung parasite: its reads likely hold its host's DNA",
}
# What reading the papers and records taught, species by species.
MANUAL_NOTES = {
    "Kwoniella sp. B9012": [
        "its BioSample names strain B9013; its paper (Coelho et al. 2024) and runs, B9012"
    ],
    "Macrocybe indica": [
        "its data are described by a dataset record, not a paper: "
        "https://doi.org/10.6084/m9.figshare.25090865 (also in USDA's Ag Data Commons)"
    ],
}
LICHEN = "a lichen-forming fungus: a thallus' DNA holds its photobiont's and bacteria's"


def size_text(b):
    if b != b:
        return "NA"
    return f"{b / 1e6:.1f}m" if b >= 1e6 else f"{b / 1e3:.0f}k"


rows = []
for _, s in sel.iterrows():
    sp = s.species_taxid
    flags = list(s["flags"])
    chem, chem_why, medq = chemistry(sp)
    hic_runs = runs[(runs.species_taxid == sp) & (runs.kind == "hic")].run.tolist()
    enz, enz_why = ("", "")
    if hic_runs:
        calls = [enzymes_of(r) for r in hic_runs]
        enz, enz_why = calls[0]
        if len({c[0] for c in calls}) > 1:
            flags.append(
                "its Hi-C runs disagree on their enzymes: "
                + "; ".join(f"{r} {c[0]}" for r, c in zip(hic_runs, calls, strict=True))
            )
        v = [hic_valid.loc[r] for r in hic_runs if r in hic_valid.index]
        if v and float(v[0].different_sequences + v[0].over_10kb) < 0.1:
            flags.append(
                f"weak Hi-C: {float(v[0].different_sequences + v[0].over_10kb):.0%} of its mapped pairs far apart"
            )
    n_chr = chrom.loc[sp, "n_chromosomes"] if sp in chrom.index else None
    n_chr = int(n_chr) if n_chr is not None and n_chr == n_chr else None
    ploidy = "2" if (s["class"] == "Pucciniomycetes" or s.species in DIPLOID) else "NA"
    if s["class"] == "Pucciniomycetes":
        flags.append("dikaryotic: its two nuclei's haplotypes both assemble (ploidy 2)")
        if n_chr and n_chr > 25:
            n_chr = n_chr // 2  # a phased assembly counts both haplotypes
    model, model_lca = augustus_model(sp)
    # The genome to measure against: the reads' own assembly (their BioSample), else
    # their BioProject's, else the species' reference.
    samples = set(runs[(runs.species_taxid == sp)]["sample"])
    studies = set(runs[(runs.species_taxid == sp)].study)
    mine = asm[asm.species_taxid == sp]
    group, no_asm = s["group"], bool(s.no_ncbi_assembly)
    if no_asm:
        # A strain already assembled under another name (a new species' name, a strain's
        # own taxon): of the same genus, the same strain or BioSample.
        strains_n = {
            load.norm(x)
            for x in re.split(r"[,;]", str(s.strain))
            if len(load.norm(x)) >= 4
        }
        # The same BioSample under any name (one was filed under another genus); the same
        # strain name within the genus (a strain name alone can recur across genera).
        named = asm[
            asm.biosample.isin(samples)
            | (
                (asm.organism_name.str.split().str[0] == s.genus)
                & (
                    asm.infraspecific_name.fillna("")
                    .map(
                        lambda v, names=strains_n: load.norm(v.split("=")[-1]) in names
                    )
                    .astype(bool)
                    | asm.isolate.fillna("")
                    .map(lambda v, names=strains_n: load.norm(v) in names)
                    .astype(bool)
                )
            )
        ]
        if len(named):
            mine = named
            no_asm = False
            group = "A" if group == "A+B" else group
            flags.append(
                f"assembled already, as {named.iloc[0].organism_name} ({named.iloc[0].assembly_accession}): "
                "not a species without a genome"
            )
    own = mine[mine.biosample.isin(samples)]
    proj = mine[mine.bioproject.isin(studies)]
    strains = {load.norm(x) for x in str(s.strain).split(",") if len(load.norm(x)) >= 2}
    same_strain = mine[
        mine.infraspecific_name.fillna("")
        .map(lambda v, names=strains: load.norm(v.split("=")[-1]) in names)
        .astype(bool)
    ]
    chromosomal = lambda d: d[d.level_rank <= 1]  # noqa: E731
    # The same strain before any level: another strain's chromosomes measure its own
    # differences as errors.
    for d, how in (  # noqa: B007 (how is read after the loop)
        (chromosomal(own), "the reads' own BioSample"),
        (chromosomal(same_strain), "the same strain"),
        (own, "the reads' own BioSample"),
        (same_strain, "the same strain"),
        (chromosomal(mine), "the species' reference, another strain"),
        (mine, "the species' reference, another strain"),
    ):
        if len(d):
            a = d.iloc[0]
            break
    else:
        a, how = None, ""
    exclude = ""
    if group == "B" and not no_asm:
        exclude = "assembled already, under another name: so not in group B; nor in A, its Hi-C and WGS not of its BioSample"
    elif s.species in NOT_A_SPECIES:
        exclude = NOT_A_SPECIES[s.species]
    elif HYBRID.search(s.species) or s.species in HYBRID_NAMES:
        exclude = "an interspecific hybrid or fusant"
    elif s.species in DONE:
        exclude = "in the yeast pool already run (docs/real-runs.md)"
    flags += MANUAL_NOTES.get(s.species, [])
    host = HOST.get(s.phylum) or HOST.get(s.genus)
    if host:
        flags.append(host)
    if s["class"] == "Lecanoromycetes":
        flags.append(LICHEN)
    if s.genome_size != s.genome_size:
        flags.append("genome size unknown")
    elif s.size_source == "genus median":
        flags.append("genome size the genus' median: no assembly of the species")
    ont_q = [
        float(ont_probe.loc[r, "median_q"])
        for r in runs[(runs.species_taxid == sp) & (runs.kind == "ont")].run
        if r in ont_probe.index and ont_probe.loc[r, "q_symbols"] > 3
    ]
    if len(ont_q) > 1 and max(ont_q) - min(ont_q) > 3:
        flags.append(
            "its nanopore runs differ in quality ("
            + ", ".join(f"Q{q:.1f}" for q in ont_q)
            + "): R9 and R10 reads may be mixed; the chemistry is the largest run's"
        )
    if chem == "NA" or "assumed" in chem_why or "2D" in chem_why:
        flags.append("chemistry: " + chem_why)
    rows.append(
        {
            "id": s.id,
            "species": s.species,
            "species_taxid": sp,
            "group": group,
            "pool": "",
            "phylum": s.phylum,
            "class": s["class"],
            "order": s["order"],
            "family": s.family,
            "genus": s.genus,
            "strain": s.strain,
            "biosample": s["sample"],
            "genome_size": s.genome_size,
            "size_source": s.size_source,
            "n_chromosomes": n_chr,
            "ploidy": ploidy,
            "genetic_code": s.genetic_code,
            "busco_lineage": s.busco_lineage,
            "chemistry": chem,
            "chemistry_evidence": chem_why,
            "median_read_q": medq,
            "ont_runs": s.ont_runs,
            "ont_bases": s.ont_bases,
            "ont_depth": s.ont_cov,
            "ont_mean_len": s.ont_mean_len,
            "ont_year": s.ont_year,
            "ont_model": s.ont_model,
            "hic": s.hic,
            "hic_enzymes": enz,
            "hic_evidence": enz_why,
            "wgs": s.wgs,
            "rna": s.rna,
            "augustus_model": model,
            "augustus_shared": model_lca,
            "reference": a.assembly_accession if a is not None else "",
            "reference_level": a.assembly_level if a is not None else "",
            "reference_strain": a.infraspecific_name if a is not None else "",
            "reference_from": how,
            "no_ncbi_assembly": no_asm,
            "is_ref_strain": s.is_ref_strain,
            "flags": "; ".join(dict.fromkeys(flags)),
            "exclude": exclude,
        }
    )
cat = pd.DataFrame(rows)

# ---------------------------------------------------------------- pools
cat["sig"] = (
    np.where(cat.hic != "", "h", "")
    + np.where(cat.wgs != "", "w", "")
    + np.where(cat.rna != "", "r", "")
)
cat["tier"] = np.where(
    cat.phylum.isin(list(HOST)) | cat.genus.isin(list(HOST)),
    "host",
    np.where(cat.genome_size > 100e6, "big", ""),
)
TARGET, MAX_SIZE, MIN_SIZE, SPAN = 5, 6, 3, 1.8  # a big genome's pool: SPAN 2.5


def deal(members: pd.DataFrame) -> list[list[int]]:
    """Pools of distant species of similar sizes: each species, in size order, joins the
    open pool nearest in size that holds no species of its genus (and the fewest of its
    family), within SPAN times its size; else opens one. Pools under MIN_SIZE are then
    merged where a genus allows."""
    m = members.assign(size=members.genome_size.fillna(members.genome_size.median()))
    m = m.sort_values("size")
    pools: list[dict] = []
    for i, r in m.iterrows():
        best, best_key = None, None
        for p in pools:
            if p["closed"] or r.genus in p["genera"]:
                continue
            mean = math.exp(np.mean(np.log(p["sizes"])))
            ratio = max(r["size"], mean) / min(r["size"], mean)
            if ratio > (2.5 if r["size"] > 100e6 else SPAN):
                continue
            key = (
                p["families"][r.family],
                len(p["idx"]) < TARGET and -len(p["idx"]),
                ratio,
            )
            if best_key is None or key < best_key:
                best, best_key = p, key
        if best is None:
            best = {
                "idx": [],
                "genera": set(),
                "families": Counter(),
                "sizes": [],
                "closed": False,
            }
            pools.append(best)
        best["idx"].append(i)
        best["genera"].add(r.genus)
        best["families"][r.family] += 1
        best["sizes"].append(r["size"])
        if len(best["idx"]) >= TARGET:
            best["closed"] = True
    # Merge pools under MIN_SIZE into others with room, nearest in size, no shared genus.
    changed = True
    while changed:
        changed = False
        small = [p for p in pools if len(p["idx"]) < MIN_SIZE]
        for p in small:
            mean = np.mean(p["sizes"])
            options = [
                q
                for q in pools
                if q is not p
                and len(q["idx"]) + len(p["idx"]) <= MAX_SIZE
                and not (q["genera"] & p["genera"])
                and max(np.mean(q["sizes"]), mean) / min(np.mean(q["sizes"]), mean)
                <= 2 * SPAN
            ]
            if not options:
                continue
            q = min(options, key=lambda q: abs(math.log(np.mean(q["sizes"]) / mean)))
            q["idx"] += p["idx"]
            q["genera"] |= p["genera"]
            q["families"] += p["families"]
            q["sizes"] += p["sizes"]
            pools.remove(p)
            changed = True
            break
    # Rebalance: a pool still under MIN_SIZE takes, from a pool above it, the member
    # nearest its size whose genus it does not hold.
    sizes = m["size"].to_dict()
    genus = m.genus.to_dict()
    for _ in range(50):
        small = [p for p in pools if len(p["idx"]) < MIN_SIZE]
        moved = False
        for p in small:
            mean = math.exp(np.mean(np.log(p["sizes"])))
            best = None
            for q in pools:
                if q is p or len(q["idx"]) <= MIN_SIZE:
                    continue
                for i in q["idx"]:
                    if genus[i] in p["genera"]:
                        continue
                    d = abs(math.log(sizes[i] / mean))
                    if best is None or d < best[0]:
                        best = (d, q, i)
            if best:
                _, q, i = best
                q["idx"].remove(i)
                q["genera"].discard(genus[i])
                q["sizes"].remove(sizes[i])
                p["idx"].append(i)
                p["genera"].add(genus[i])
                p["sizes"].append(sizes[i])
                moved = True
        if not moved:
            break
    return [p["idx"] for p in pools]


LIBS = {"h": "Hi-C", "w": "WGS", "r": "RNA-seq"}
pool_rows = []
todo = cat[cat.exclude == ""].copy()
# A species of a group too small for a pool joins a group with fewer library types:
# RNA-seq dropped first, then WGS; never Hi-C.
used_sig = todo.sig.copy()
for tier in ["", "big", "host"]:
    t = todo[todo.tier == tier]
    counts = t.groupby(used_sig[t.index]).size()
    for sig, n in counts.items():
        if n >= MIN_SIZE or tier:
            continue
        for fewer in ([sig.replace("r", "")] if "r" in sig else []) + (
            [sig.replace("w", "")] if "w" in sig and "h" in sig else []
        ):
            if fewer and counts.get(fewer, 0) >= 1:
                used_sig[t[used_sig[t.index] == sig].index] = fewer
                break
todo["use"] = used_sig
order = {"hwr": 0, "hw": 1, "hr": 2, "h": 3, "wr": 4, "w": 5}
for (tier, sig), g in sorted(
    todo.groupby(["tier", "use"]),
    key=lambda x: ({"": 0, "big": 1, "host": 2}[x[0][0]], order[x[0][1]]),
):
    groups = deal(g)
    groups = sorted(groups, key=lambda idx: np.nanmedian(todo.loc[idx, "genome_size"]))
    for n, idx in enumerate(groups, 1):
        name = f"{tier + '-' if tier else ''}{sig}-{n:02d}"
        todo.loc[idx, "pool"] = name
        pool_rows.append(
            {
                "pool": name,
                "tier": tier or "main",
                "libraries": sig,
                "species": len(idx),
            }
        )
cat.loc[todo.index, "pool"] = todo.pool
cat.loc[todo.index, "use"] = todo.use
pools = pd.DataFrame(pool_rows)
print(
    pools.groupby(["tier", "libraries"]).agg(
        pools=("pool", "size"), species=("species", "sum")
    )
)

# Genus or family shared within a pool: a check.
for p, g in cat[cat.pool != ""].groupby("pool"):
    assert g.genus.is_unique or (g.genus == "").sum() > 1, (p, g.genus.tolist())

cat.to_pickle(W / "catalog.pkl")
pools.to_pickle(W / "pools.pkl")
print(
    len(cat),
    "species;",
    (cat.pool != "").sum(),
    "in",
    cat.pool[cat.pool != ""].nunique(),
    "pools;",
    (cat.exclude != "").sum(),
    "excluded",
)
print(
    cat.chemistry.value_counts().to_dict(),
    cat[cat.hic != ""].hic_enzymes.value_counts().to_dict(),
)
