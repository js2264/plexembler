"""Shared loaders: NCBI taxonomy (fungi), ENA runs classified by data type.

Imported by the analysis scripts; WORK is the work folder.
"""

import json
import re
from functools import cache, lru_cache
from pathlib import Path

import pandas as pd

WORK = Path(__file__).resolve().parent.parent / "work"
NCBI = WORK / "ncbi"

SHORT = {"ILLUMINA", "BGISEQ", "DNBSEQ", "ELEMENT", "ULTIMA"}


@lru_cache(maxsize=1)
def taxonomy():
    nodes = pd.read_csv(
        NCBI / "fungi_nodes.tsv",
        sep="\t",
        header=None,
        dtype=str,
        names=["tax_id", "parent", "rank", "gc", "gc_inherited"],
    ).set_index("tax_id")
    ranked = pd.read_csv(
        NCBI / "fungi_rankedlineage.tsv",
        sep="\t",
        header=None,
        dtype=str,
        names=[
            "tax_id",
            "name",
            "species",
            "genus",
            "family",
            "order",
            "class",
            "phylum",
            "kingdom",
            "domain",
        ],
        keep_default_na=False,
    ).set_index("tax_id")
    merged = {}
    for line in (NCBI / "merged.dmp").open():
        old, new = [x.strip() for x in line.split("|")[:2]]
        merged[old] = new
    return nodes, ranked, merged


def species_of(tax_id: str):
    """The species-rank tax ID above (or at) tax_id, or None."""
    nodes, _, merged = taxonomy()
    t = merged.get(str(tax_id), str(tax_id))
    seen = 0
    while t in nodes.index and seen < 60:
        if nodes.at[t, "rank"] == "species":
            return t
        parent = nodes.at[t, "parent"]
        if parent == t:
            break
        t, seen = parent, seen + 1
    return None


@cache
def species_cached(tax_id: str):
    return species_of(tax_id)


def lineage(tax_id: str) -> dict:
    _, ranked, merged = taxonomy()
    t = merged.get(str(tax_id), str(tax_id))
    if t not in ranked.index:
        return {}
    row = ranked.loc[t]
    return {k: row[k] for k in ["name", "genus", "family", "order", "class", "phylum"]}


def ancestors(tax_id: str) -> list:
    nodes, _, merged = taxonomy()
    t = merged.get(str(tax_id), str(tax_id))
    out = []
    while t in nodes.index and len(out) < 60:
        out.append(t)
        parent = nodes.at[t, "parent"]
        if parent == t:
            break
        t = parent
    return out


def genetic_code(tax_id: str) -> str:
    nodes, _, merged = taxonomy()
    t = merged.get(str(tax_id), str(tax_id))
    return nodes.at[t, "gc"] if t in nodes.index else "1"


def norm(s) -> str:
    """A strain or isolate name, compared without case or punctuation."""
    return re.sub(r"[^a-z0-9]", "", str(s or "").lower())


def blacklist(kind: str) -> set:
    path = WORK / "blacklist.tsv"
    if not path.exists():
        return set()
    b = pd.read_csv(path, sep="\t")
    return set(b[b.kind == kind].run)


def _num(df, cols):
    for c in cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def ont_runs() -> pd.DataFrame:
    df = pd.DataFrame(json.load((WORK / "ena_ont.json").open()))
    df = _num(df, ["read_count", "base_count"])
    df["mean_len"] = df.base_count / df.read_count
    keep = (
        (df.library_source == "GENOMIC")
        & df.library_strategy.isin(["WGS", "OTHER", "WGA", "POOLCLONE"])
        & (df.fastq_ftp.fillna("") != "")
        & (df.mean_len >= 1000)
        & ~df.run_accession.isin(blacklist("ont"))
    )
    return df[keep].copy()


HIC_TEXT = re.compile(
    r"((?<![a-z])hi-?c(?![a-z])|omni-?c|micro-?c|\barima\b|proximo|dovetail|"
    r"chromatin conformation|proximity[- ]?ligat|\b3c-seq\b|\bin situ hi)",
    re.I,
)


def hic_runs() -> pd.DataFrame:
    a = pd.DataFrame(json.load((WORK / "ena_hic.json").open()))
    b = pd.DataFrame(json.load((WORK / "ena_hiclike.json").open()))
    text = (
        b.library_name.fillna("")
        + " | "
        + b.experiment_title.fillna("")
        + " | "
        + b.library_construction_protocol.fillna("")
        + " | "
        + b.sample_title.fillna("")
        + " | "
        + b.sample_alias.fillna("")
    )
    b = b[
        text.str.contains(HIC_TEXT)
        & ~b.library_strategy.isin(["RNA-Seq", "AMPLICON", "ChIP-Seq"])
    ]
    b = b[b.library_source.isin(["GENOMIC", "OTHER"])]
    df = pd.concat(
        [a.assign(hic_by="strategy"), b.assign(hic_by="text")], ignore_index=True
    )
    df = _num(df, ["read_count", "base_count"])
    df = df[df.instrument_platform.isin(SHORT) & (df.library_layout == "PAIRED")]
    df = df[df.fastq_ftp.fillna("").str.count(";") >= 1]
    df = df[~df.run_accession.isin(blacklist("hic"))]
    return df.drop_duplicates("run_accession").copy()


def wgs_runs() -> pd.DataFrame:
    df = pd.read_csv(WORK / "ena_wgs.tsv", sep="\t", dtype=str, keep_default_na=False)
    df = _num(df, ["read_count", "base_count"])
    keep = df.library_strategy.isin(["WGS", "WGA"]) & ~df.library_selection.isin(
        [
            "Restriction Digest",
            "Reduced Representation",
            "ChIP",
            "MNase",
            "Hybrid Selection",
            "PCR",
            "MDA",
            "padlock probes capture method",
        ]
    )
    return df[keep].copy()


def rna_runs() -> pd.DataFrame:
    df = pd.read_csv(WORK / "ena_rna.tsv", sep="\t", dtype=str, keep_default_na=False)
    df = _num(df, ["read_count", "base_count"])
    keep = df.library_strategy.isin(["RNA-Seq", "ssRNA-seq"])
    return df[keep].copy()


def add_species(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["species_taxid"] = df.tax_id.astype(str).map(species_cached)
    return df
