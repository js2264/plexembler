"""A pool's report: its species, each library's split between them, the
identity between them, the screen, and the pool's Hi-C map.

``plexembler pool-report`` reads the files the pipeline wrote for a pool and
for its species, each known by its name, as ``plexembler report`` does
(docs/plan.md, M6):

====================================  =====================================
File                                  What the report takes from it
====================================  =====================================
``<pool>.<library>.split.json``       each library's split on the final
                                      genomes (and each RNA-seq library's)
``<pool>.ani_pairs.tsv``              the ANI of each two of its species
``<pool>.screen.tsv``                 the screen's verdicts, by species
``<pool>.genome.qc.species.tsv``      its Hi-C map's checks, by species
``<pool>.genome.network.tsv``         its Hi-C contacts between species
``<species>.report.txt``              each species' report: its numbers,
                                      and its page, beside it
``<species>.ambiguous.tsv``           each gene's reads another species'
                                      transcripts explain too (Salmon)
====================================  =====================================

It writes ``<pool>.report.txt``, ``<pool>.report_mqc.yaml`` and
``<pool>.report.html``, whose species link to their own pages, at
``species/<species>/<species>.report.html`` beside ``pools/<pool>/``.
"""

from __future__ import annotations

import json
import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import __version__, figures
from ._report import Report, Tool, report_section, write_report
from .report import TEMPLATES, Rows, number, read_tsv

logger = logging.getLogger(__name__)

POOL_TOOL = Tool(
    name="plexembler",
    version=__version__,
    format_version=1,
    columns=(
        ("species", "pool", {"title": "Species", "description": "The pool's species", "format": "{:,.0f}"}),
        ("libraries", "pool", {"title": "Libraries", "description": "The pool's libraries", "format": "{:,.0f}"}),
        ("closest_ani", "pool", {"title": "Closest ANI (%)", "description": "The ANI of its two closest species", "suffix": "%", "format": "{:,.1f}"}),
        ("hic_between_species_pct", "pool", {"title": "Hi-C between species (%)", "description": "Its Hi-C contacts between two species, of all its contacts", "suffix": "%", "format": "{:,.2f}"}),
    ),
    id="plexembler_pool_report",
    description="each pool's species, the identity between them and its Hi-C contacts between them (plexembler pool-report)",
    docs="https://js2264.github.io/plexembler/formats/#the-report-of-a-pool",
    template=TEMPLATES / "pool.html.j2",
)  # fmt: skip

#: A gene sharing this share of its reads or more with another species'
#: transcripts is counted as shared.
SHARED = 0.25


@dataclass
class PoolInputs:
    """A pool's files, each known by its name."""

    splits: list[Path] = field(default_factory=list)
    ani: Path | None = None
    screen: Path | None = None
    hic_qc: Path | None = None
    network: Path | None = None
    reports: dict[str, Path] = field(default_factory=dict)
    ambiguous: dict[str, Path] = field(default_factory=dict)


def sort_pool_files(files: list[Path], pool: str) -> PoolInputs:
    """A pool's files, each known by its name; the others, left out."""
    found = PoolInputs()
    escaped = re.escape(pool)
    for path in files:
        name = path.name
        if re.fullmatch(rf"{escaped}\..+\.split\.json", name):
            found.splits.append(path)
        elif name == f"{pool}.ani_pairs.tsv":
            found.ani = path
        elif name == f"{pool}.screen.tsv":
            found.screen = path
        elif name == f"{pool}.genome.qc.species.tsv":
            found.hic_qc = path
        elif name == f"{pool}.genome.network.tsv":
            found.network = path
        elif name.endswith(".report.txt"):
            found.reports[name.removesuffix(".report.txt")] = path
        elif name.endswith(".ambiguous.tsv"):
            found.ambiguous[name.removesuffix(".ambiguous.tsv")] = path
        else:
            logger.debug("%s: not a file the pool's report reads", name)
    found.splits.sort()
    return found


def read_sections(path: Path) -> dict[str, dict[str, str | None]]:
    """A report.txt's sections, each its keys and their values as text (NA,
    None); its tables left out (the kit's read_txt needs pandas)."""
    sections: dict[str, dict[str, str | None]] = {}
    current: dict[str, str | None] | None = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        heading = re.fullmatch(r"\[(table: )?([a-z][a-z0-9_]*)\]", line.strip())
        if heading:
            current = (
                None if heading.group(1) else sections.setdefault(heading.group(2), {})
            )
            continue
        if current is not None:
            key, _, value = line.partition(" ")
            current[key] = None if value.strip() in ("", "NA") else value.strip()
    return sections


def library_of(path: Path, pool: str) -> str:
    """A split's library: its file's name, the pool and the suffix left out."""
    return path.name.removeprefix(f"{pool}.").removesuffix(".split.json")


def split_parts(split: dict, species: list[str]) -> dict[str, float]:
    """What became of a library's pairs, in percent of them: each species'
    share, those held out and duplicated, those between species, ambiguous,
    divergent and unmapped."""
    total = split.get("pairs") or 0
    if not total:
        return {}
    counts = {s: split.get("species", {}).get(s, {}).get("pairs", 0) for s in species}
    counts |= {
        "held out": split.get("holdout", 0),
        "duplicates": split.get("duplicates", 0),
        "between species": split.get("between_species", 0),
        "ambiguous": split.get("ambiguous", 0),
        "divergent": split.get("divergent", 0),
        "unmapped": split.get("unmapped", 0),
    }
    return {part: 100 * count / total for part, count in counts.items()}


def build_pool(
    pool: str, files: list[Path], types: dict[str, str] | None = None
) -> Report:
    """A pool's report, from its files and its species'."""
    inputs = sort_pool_files(files, pool)
    types = types or {}
    report = Report()
    report.sections["report"] = report_section(
        POOL_TOOL, pool, {"pool": pool, "files": len(files)}
    )

    # The libraries in the samplesheet's order of kinds: WGS, Hi-C, RNA-seq.
    order = {"wgs": 0, "hic": 1, "rnaseq": 2}
    named = sorted(
        ((library_of(path, pool), path) for path in inputs.splits),
        key=lambda item: (order.get(types.get(item[0], ""), 3), item[0]),
    )
    splits = {
        library: json.loads(path.read_text(encoding="utf-8")) for library, path in named
    }
    species = sorted(
        set(inputs.reports)
        | {s for split in splits.values() for s in split.get("species", {})}
    )

    rows = []
    for name in species:
        sections = read_sections(inputs.reports[name]) if name in inputs.reports else {}
        genome = sections.get("genome", {})
        quality = sections.get("quality", {})
        annotation = sections.get("annotation", {})
        rows.append(
            (
                name,
                number(genome.get("length_mb")),
                number(genome.get("chromosomes")),
                number(genome.get("t2t")),
                number(quality.get("busco_complete")),
                number(quality.get("qv")),
                number(annotation.get("genes")),
            )
        )
    report.tables["species"] = Rows(
        ["species", "length_mb", "chromosomes", "t2t", "busco_complete", "qv", "genes"],
        rows,
    )

    libraries, shares = [], []
    # What became of each library's pairs; a library of none has none.
    library_parts: list[dict[str, float]] = []
    for library, split in splits.items():
        total = split.get("pairs") or 0

        def pct(count: int, total: int = total) -> float | None:
            return round(100 * count / total, 2) if total else None

        libraries.append(
            (
                library,
                types.get(library, "NA"),
                total,
                pct(split.get("kept", 0)),
                pct(split.get("ambiguous", 0)),
                pct(split.get("between_species", 0)),
                pct(split.get("divergent", 0)),
                pct(split.get("unmapped", 0)),
                None if split.get("epsilon") is None else round(split["epsilon"], 4),
            )
        )
        for name, values in split.get("species", {}).items():
            share = values.get("share")
            shares.append(
                (
                    library,
                    name,
                    values.get("pairs", 0),
                    None if share is None else round(share, 4),
                )
            )
        library_parts.append(split_parts(split, species))
    names = list(dict.fromkeys(part for found in library_parts for part in found))
    parts = {
        part: [round(found.get(part, 0.0), 2) for found in library_parts]
        for part in names
    }
    if libraries:
        report.tables["libraries"] = Rows(
            ["library", "type", "pairs", "kept_pct", "ambiguous_pct", "between_species_pct", "divergent_pct", "unmapped_pct", "epsilon"],
            libraries,
        )  # fmt: skip
        report.tables["shares"] = Rows(["library", "species", "pairs", "share"], shares)
        shown = {part: values for part, values in parts.items() if any(values)}
        drawn = figures.composition([row[0] for row in libraries], shown)
        if drawn is not None:
            report.plots["plot-composition"] = drawn

    closest_ani = None
    if inputs.ani is not None:
        pairs = [
            (
                row["species_a"],
                row["species_b"],
                number(row.get("ani")),
                row.get("verdict"),
            )
            for row in read_tsv(inputs.ani)
        ]
        report.tables["ani"] = Rows(["species_a", "species_b", "ani", "verdict"], pairs)
        known = [ani for _a, _b, ani, _verdict in pairs if ani is not None]
        closest_ani = max(known) if known else None
        names = sorted({name for a, b, _ani, _v in pairs for name in (a, b)})
        identity = {(a, b): ani for a, b, ani, _verdict in pairs}
        drawn = figures.heatmap(
            names,
            [
                [
                    100.0 if a == b else identity.get((a, b), identity.get((b, a)))
                    for b in names
                ]
                for a in names
            ],
            "ANI (%)",
        )
        if drawn is not None:
            report.plots["plot-ani"] = drawn

    if inputs.screen is not None:
        verdicts: dict[str, dict[str, int]] = {}
        for row in read_tsv(inputs.screen):
            counted = verdicts.setdefault(row["species"], {})
            counted[row["verdict"]] = counted.get(row["verdict"], 0) + 1
        report.tables["screen"] = Rows(
            ["species", "keep", "move", "drop", "organelle"],
            [
                (name, *(counted.get(v, 0) for v in ("keep", "move", "drop", "organelle")))
                for name, counted in sorted(verdicts.items())
            ],
        )  # fmt: skip

    between = None
    if inputs.network is not None:
        contacts: dict[tuple[str, str], float] = {}
        for row in read_tsv(inputs.network):
            contacts[(row["node1"], row["node2"])] = float(row["value"])
        total = sum(contacts.values())
        mixed = sum(value for (a, b), value in contacts.items() if a != b)
        between = round(100 * mixed / total, 2) if total else None
        names = sorted({n for key in contacts for n in key} - {"__unbinned__"})
        own = {
            a: sum(v for (x, y), v in contacts.items() if a in (x, y)) for a in names
        }
        drawn = figures.heatmap(
            names,
            [
                [
                    round(100 * contacts.get((a, b), contacts.get((b, a), 0.0)) / own[a], 2)
                    if own[a]
                    else None
                    for b in names
                ]
                for a in names
            ],
            "% of its contacts",
        )  # fmt: skip
        if drawn is not None:
            report.plots["plot-contacts"] = drawn
    if inputs.hic_qc is not None:
        report.tables["hic_map"] = Rows(
            ["species", "contacts_within_ratio", "contacts_with_others"],
            [
                (
                    row["name"],
                    number(row.get("qc_intra_genome_ratio")),
                    number(row.get("qc_inter_genome")),
                )
                for row in read_tsv(inputs.hic_qc)
            ],
        )

    shared_rows = []
    for name, path in sorted(inputs.ambiguous.items()):
        table = read_tsv(path)
        for library in [c for c in (table[0] if table else {}) if c != "gene"]:
            values = [number(row[library]) for row in table]
            known = [v for v in values if v is not None]
            shared = sum(v >= SHARED for v in known)
            shared_rows.append(
                (
                    name,
                    library,
                    len(known),
                    shared,
                    round(100 * shared / len(known), 2) if known else None,
                )
            )
    if shared_rows:
        report.tables["shared_reads"] = Rows(
            ["species", "library", "genes", "genes_shared", "shared_pct"], shared_rows
        )

    report.sections["pool"] = {
        "species": len(species),
        "libraries": len(splits),
        "closest_ani": closest_ani,
        "hic_between_species_pct": between,
    }
    return report


def write_pool(
    pool: str,
    files: list[Path],
    outdir: Path,
    types: dict[str, str] | None = None,
    species_root: str = "../../species",
) -> list[str]:
    """Write a pool's report in outdir: its text, MultiQC row and page, its
    species linked to their own pages (``species_root``, from outdir)."""
    report = build_pool(pool, files, types)
    names = [row[0] for row in report.tables["species"].rows]
    links = {
        "files": [f"{pool}.report.txt", f"{pool}.report_mqc.yaml"],
        "species": {
            name: f"{species_root}/{name}/{name}.report.html" for name in names
        },
    }
    paths = write_report(
        report, str(outdir), POOL_TOOL, figures=report.plots or None, links=links
    )
    section = report.sections["pool"]
    logger.info(
        "%s: %d species, %d libraries; the closest two at %s %% ANI; %s %% of its "
        "Hi-C contacts between species",
        pool,
        section["species"],
        section["libraries"],
        "NA" if section["closest_ani"] is None else section["closest_ani"],
        "NA"
        if section["hic_between_species_pct"] is None
        else section["hic_between_species_pct"],
    )
    return paths
