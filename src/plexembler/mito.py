"""A species' mitochondrial genes: MFannot's masterfile, as GFF3 and a table.

MFannot (Lang et al. 2023) annotates a mitochondrial genome with the yeast
mitochondrial code (table 3) and writes its features into the genome's
masterfile: each sequence line starts with the position of its first base,
and a feature's ends are comment lines between them, ``; G-cox2 ==> start``
and ``; G-cox2 ==> end`` on the forward strand, ``<==`` on the reverse. A
gene's exons and introns are features of their own (``cox1-E1``,
``cox1-I1``), and an open reading frame in an intron one more
(``cox1-I1-orf777``). ``plexembler mito`` reads them (docs/plan.md, M4) and
writes:

- ``<prefix>.mito.gff3``: a ``gene`` per gene, and under it its exons (or the
  gene whole), as ``CDS`` for a protein, ``tRNA``, ``rRNA`` or ``ncRNA`` for
  an RNA; an intron's ORF a gene of its own;
- ``<prefix>.mito.tsv``: a row per gene: its name, kind, place, strand and
  exons.

The genes are named after MFannot's (``cox1``, ``trnA(ugc)``), prefixed with
the sequence's species: ``<prefix>_mt_cox1``.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

logger = logging.getLogger(__name__)

#: A feature's end: ``; G-cox2 ==> start`` (its name, the arrow, which end).
_MARK = re.compile(r"^;+\s+G-(\S+)\s+(==>|<==)\s+(start|end)\b")
#: A sequence line: the position of its first base, then bases.
_SEQUENCE = re.compile(r"^\s*(\d+)\s+(\S.*)$")
#: An exon's or an intron's name: its gene's, then E or I and a number.
_PART = re.compile(r"^(.+)-([EI])(\d+)$")


@dataclass
class Feature:
    """A feature of the masterfile: its name, its first and last bases (1-based),
    its strand."""

    name: str
    start: int = 0
    end: int = 0
    strand: str = "+"


@dataclass
class Gene:
    """A gene, its kind (protein, tRNA, rRNA, ncRNA), its place, its exons."""

    name: str
    kind: str
    start: int
    end: int
    strand: str
    exons: list[tuple[int, int]] = field(default_factory=list)


def kind_of(name: str) -> str:
    """A gene's kind, by MFannot's name: tRNA, rRNA, ncRNA or protein."""
    if name.startswith("trn"):
        return "tRNA"
    if name in ("rns", "rnl", "rrn5"):
        return "rRNA"
    if name.startswith("rnp"):
        return "ncRNA"
    return "protein"


def read_masterfile(path: Path) -> tuple[str, list[Feature]]:
    """The masterfile's sequence name and its features, in its order.

    Raises
    ------
    ValueError
        When a feature has no end, or the file has no sequence.
    """
    name = ""
    following = 1  # the position of the next base
    opened: dict[str, Feature] = {}
    features: list[Feature] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split(maxsplit=1)[0] if line[1:].strip() else ""
                continue
            mark = _MARK.match(line)
            if mark:
                feature_name, arrow, _end = mark.groups()
                if feature_name not in opened:
                    feature = Feature(feature_name, start=following)
                    feature.strand = "+" if arrow == "==>" else "-"
                    opened[feature_name] = feature
                else:
                    feature = opened.pop(feature_name)
                    feature.end = following - 1
                    features.append(feature)
                continue
            sequence = _SEQUENCE.match(line)
            if sequence and not line.startswith(";"):
                bases = sum(c.isalpha() for c in sequence[2])
                following = int(sequence[1]) + bases
    if not name:
        raise ValueError(f"{path}: no sequence in it")
    if opened:
        raise ValueError(f"{path}: features without an end: {', '.join(opened)}")
    return name, sorted(features, key=lambda f: (f.start, f.end))


def genes(features: list[Feature]) -> list[Gene]:
    """The genes of a masterfile's features: each gene with its exons, an
    intron's ORF a gene of its own; introns themselves left out."""
    exons: dict[str, list[tuple[int, int]]] = {}
    for feature in features:
        part = _PART.match(feature.name)
        if part and part[2] == "E":
            exons.setdefault(part[1], []).append((feature.start, feature.end))
    found = []
    for feature in features:
        if _PART.match(feature.name):
            continue
        gene = Gene(
            feature.name,
            kind_of(feature.name.rsplit("-", 1)[-1]),
            feature.start,
            feature.end,
            feature.strand,
            sorted(exons.get(feature.name, [(feature.start, feature.end)])),
        )
        found.append(gene)
    return found


def write_outputs(
    sequence: str, found: list[Gene], outdir: Path, prefix: str
) -> tuple[Path, Path]:
    """``<prefix>.mito.gff3`` and ``<prefix>.mito.tsv``."""
    outdir.mkdir(parents=True, exist_ok=True)
    gff3 = outdir / f"{prefix}.mito.gff3"
    table = outdir / f"{prefix}.mito.tsv"
    part = {"protein": "CDS", "tRNA": "tRNA", "rRNA": "rRNA", "ncRNA": "ncRNA"}
    with gff3.open("w", encoding="ascii") as sink:
        sink.write("##gff-version 3\n")
        for gene in found:
            gene_id = f"{prefix}_mt_{gene.name}"
            sink.write(
                f"{sequence}\tMFannot\tgene\t{gene.start}\t{gene.end}\t.\t{gene.strand}\t.\t"
                f"ID={gene_id};Name={gene.name};gene_biotype={gene.kind}\n"
            )
            for index, (start, end) in enumerate(gene.exons, start=1):
                phase = "0" if gene.kind == "protein" else "."
                sink.write(
                    f"{sequence}\tMFannot\t{part[gene.kind]}\t{start}\t{end}\t.\t{gene.strand}\t"
                    f"{phase}\tID={gene_id}.{index};Parent={gene_id}\n"
                )
    with table.open("w", encoding="ascii") as sink:
        sink.write("gene\tname\tkind\tsequence\tstart\tend\tstrand\texons\n")
        for gene in found:
            sink.write(
                f"{prefix}_mt_{gene.name}\t{gene.name}\t{gene.kind}\t{sequence}\t"
                f"{gene.start}\t{gene.end}\t{gene.strand}\t{len(gene.exons)}\n"
            )
    return gff3, table


def annotate(masterfile: Path, outdir: Path, prefix: str) -> list[Gene]:
    """Read MFannot's masterfile and write its genes."""
    sequence, features = read_masterfile(masterfile)
    found = genes(features)
    write_outputs(sequence, found, outdir, prefix)
    kinds = {
        kind: sum(g.kind == kind for g in found)
        for kind in ("protein", "rRNA", "tRNA", "ncRNA")
    }
    logger.info(
        "%s: %d genes on %s: %d proteins, %d rRNAs, %d tRNAs, %d other RNAs",
        prefix,
        len(found),
        sequence,
        kinds["protein"],
        kinds["rRNA"],
        kinds["tRNA"],
        kinds["ncRNA"],
    )
    return found
