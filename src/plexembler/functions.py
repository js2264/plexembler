"""Each gene's functions: eggNOG-mapper's and InterProScan's, in one table.

``plexembler functions`` reads what eggNOG-mapper (orthologues' names, GO,
KEGG, EC, Pfam) and InterProScan (InterPro's entries and their GO terms, the
member databases' signatures) found for a species' proteins, either or both,
and writes ``<prefix>.functions.tsv``: a row per gene (docs/plan.md, M4), its
proteins' findings together, every list sorted and without repeats:

=================  ===========================================================
Column             Its source
=================  ===========================================================
``gene``           the gene, its protein's name less ``-T<n>``
``name``           eggNOG-mapper's preferred name
``description``    eggNOG-mapper's description, or InterPro's first entry's
``cog``            eggNOG-mapper's COG categories
``go``             the GO terms of both
``ec``             eggNOG-mapper's EC numbers
``kegg_ko``        eggNOG-mapper's KEGG orthologues
``pfam``           Pfam's domains: eggNOG-mapper's names, InterProScan's
                   accessions
``interpro``       InterPro's entries
=================  ===========================================================
"""

from __future__ import annotations

import logging
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

logger = logging.getLogger(__name__)

#: A protein's name, ``<gene>-T<n>``: its gene.
_TRANSCRIPT = re.compile(r"^(.+)-T\d+$")
#: A cell that says nothing.
_EMPTY = {"", "-", "NA"}


def gene_of(protein: str) -> str:
    match = _TRANSCRIPT.match(protein)
    return match[1] if match else protein


def _items(cell: str, separator: str = ",") -> list[str]:
    return [
        item.strip() for item in cell.split(separator) if item.strip() not in _EMPTY
    ]


@dataclass
class Functions:
    """A gene's findings."""

    name: str = ""
    description: str = ""
    cog: set[str] = field(default_factory=set)
    go: set[str] = field(default_factory=set)
    ec: set[str] = field(default_factory=set)
    kegg_ko: set[str] = field(default_factory=set)
    pfam: set[str] = field(default_factory=set)
    interpro: set[str] = field(default_factory=set)
    interpro_description: str = ""


def read_eggnog(path: Path, found: dict[str, Functions]) -> int:
    """eggNOG-mapper's ``.emapper.annotations``: its comments, a header line
    starting ``#query``, a row per protein. The number of proteins read.

    Raises
    ------
    ValueError
        When the file has no header.
    """
    header: list[str] | None = None
    read = 0
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#query"):
                header = line[1:].rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip():
                continue
            if header is None:
                raise ValueError(
                    f"{path}: no #query header, not eggNOG-mapper's annotations"
                )
            row = dict(zip(header, line.rstrip("\n").split("\t"), strict=False))
            entry = found.setdefault(gene_of(row["query"]), Functions())
            name = row.get("Preferred_name", "")
            if name not in _EMPTY and not entry.name:
                entry.name = name
            description = row.get("Description", "")
            if description not in _EMPTY and not entry.description:
                entry.description = description
            entry.cog.update(c for c in row.get("COG_category", "") if c.isalpha())
            entry.go.update(_items(row.get("GOs", "")))
            entry.ec.update(_items(row.get("EC", "")))
            entry.kegg_ko.update(
                k.removeprefix("ko:") for k in _items(row.get("KEGG_ko", ""))
            )
            entry.pfam.update(_items(row.get("PFAMs", "")))
            read += 1
    return read


def read_interproscan(path: Path, found: dict[str, Functions]) -> int:
    """InterProScan's TSV: no header, a row per match (protein, MD5, length,
    analysis, signature, its description, start, end, score, status, date,
    InterPro's entry, its description, GO terms, pathways). The number of
    matches read."""
    read = 0
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            if len(cells) < 11:
                continue
            entry = found.setdefault(gene_of(cells[0]), Functions())
            if cells[3] == "Pfam":
                entry.pfam.add(cells[4])
            if len(cells) > 11 and cells[11] not in _EMPTY:
                entry.interpro.add(cells[11])
                if not entry.interpro_description and len(cells) > 12:
                    entry.interpro_description = cells[12]
            if len(cells) > 13:
                entry.go.update(
                    re.sub(r"\(.*\)$", "", term) for term in _items(cells[13], "|")
                )
            read += 1
    return read


def write_table(found: dict[str, Functions], outdir: Path, prefix: str) -> Path:
    """``<prefix>.functions.tsv``: a row per gene, sorted."""
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / f"{prefix}.functions.tsv"
    columns = [
        "gene",
        "name",
        "description",
        "cog",
        "go",
        "ec",
        "kegg_ko",
        "pfam",
        "interpro",
    ]
    with path.open("w", encoding="utf-8") as sink:
        sink.write("\t".join(columns) + "\n")
        for gene in sorted(found):
            f = found[gene]
            cells = [
                gene,
                f.name or "NA",
                f.description or f.interpro_description or "NA",
                ",".join(sorted(f.cog)) or "NA",
                ",".join(sorted(f.go)) or "NA",
                ",".join(sorted(f.ec)) or "NA",
                ",".join(sorted(f.kegg_ko)) or "NA",
                ",".join(sorted(f.pfam)) or "NA",
                ",".join(sorted(f.interpro)) or "NA",
            ]
            sink.write("\t".join(cells) + "\n")
    return path


def annotate(
    outdir: Path,
    prefix: str,
    eggnog: Path | None = None,
    interproscan: Path | None = None,
) -> dict[str, Functions]:
    """Read either table or both, and write the genes' functions.

    Raises
    ------
    ValueError
        When neither table is given.
    """
    if eggnog is None and interproscan is None:
        raise ValueError(
            "no eggNOG-mapper annotations, no InterProScan table: nothing to read"
        )
    found: dict[str, Functions] = defaultdict(Functions)
    proteins = read_eggnog(eggnog, found) if eggnog else 0
    matches = read_interproscan(interproscan, found) if interproscan else 0
    write_table(found, outdir, prefix)
    logger.info(
        "%s: %d genes with a function: %d proteins of eggNOG-mapper's, %d matches of "
        "InterProScan's; %d named, %d with GO terms",
        prefix,
        len(found),
        proteins,
        matches,
        sum(bool(f.name) for f in found.values()),
        sum(bool(f.go) for f in found.values()),
    )
    return found
