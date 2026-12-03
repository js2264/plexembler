"""One candidate kept for a step: the candidates' numbers, the rules, the choice.

A step of the pipeline can make several candidates for a species, such as the
contigs of each assembler (docs/plan.md, M1). ``plexembler select`` reads each
candidate's checks, keeps one by the step's rules, copies its sequence, and
writes a table of every candidate with its numbers and the reason for the
choice, which the species' report shows.

The rules of the assembly step, in order, each breaking the ties of the one
before (a tie is a difference within the rule's tolerance):

1. the most complete, single-copy BUSCOs (complete minus duplicated);
2. the highest consensus quality (Merqury's QV);
3. the longest contig N50.

A number that a candidate lacks leaves its rule out, for every candidate.

The rule of the polishing step: the draft is the first candidate, each
polishing after it, each judged by the k-mers of the pairs held out of the
polishing, which it never saw. Where a polishing changed the draft, the
draft's k-mers that the held-out pairs lack and the polishing removed are the
ones it fixed; the k-mers it made that they lack, the ones it introduced. The
polishing kept is the one that fixed the most more than it introduced, if any
did (docs/plan.md, M2). Only the changed k-mers count: a k-mer the held-out
pairs miss by chance, in a part of the genome no polishing touched, is the
same in every candidate, and leaves the choice alone, however thin the pairs.
Without those numbers, a polishing is kept only if its QV beats the draft's
by more than the tolerance.

The rules of the scaffolding step (docs/plan.md, M3), each candidate a genome
as ``plexembler finalize`` wrote it (its table of names, its AGP, its
telomeres) with the scaffolder's joins scored (``plexembler junctions``):

1. no unsupported join left in it, unless every candidate has some;
2. the most chromosomes telomere to telomere, each of whose joins is
   supported: a join too thin to judge cannot vouch for a chromosome, and two
   chromosomes that each kept one telomere, joined end to end, would count as
   one (on a real *S. pombe* assembly, chrI kept its left telomere alone and
   chrII its right);
3. the number of its scaffolds of ``--min-chromosome`` bases or more nearest
   the species' ``n_chromosomes``, a rule left out when it is unknown;
4. the longest scaffold N50, the organelles left out.
"""

from __future__ import annotations

import csv
import gzip
import itertools
import logging
import math
import re
import shutil
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import cast

logger = logging.getLogger(__name__)

#: The steps that have rules.
STEPS = ("assembly", "polish", "scaffold")

#: BUSCO's one-line summary: C:98.5%[S:97.9%,D:0.6%],F:0.3%,M:1.2%,n:2137
_BUSCO_LINE = re.compile(
    r"C:(?P<complete>[\d.]+)%\[S:(?P<single>[\d.]+)%,D:(?P<duplicated>[\d.]+)%\],"
    r"F:(?P<fragmented>[\d.]+)%,M:(?P<missing>[\d.]+)%,n:(?P<n>\d+)"
)
#: compleasm's summary: one line per class, "S:97.90%, 2092".
_COMPLEASM_LINE = re.compile(r"^(?P<key>[SDFIMN]):(?P<value>[\d.]+)%?", re.MULTILINE)
#: A cell that says nothing: no file for this number.
_EMPTY = {"", "NA", "na", "-"}


@dataclass(frozen=True)
class Busco:
    """A BUSCO run's summary, in percent of its lineage's ``n`` genes."""

    complete: float
    single: float
    duplicated: float
    fragmented: float
    missing: float
    n: int


@dataclass(frozen=True)
class KmerChange:
    """The k-mers a polishing changed that the held-out reads lack: those of
    the draft it removed (fixed), and those it made (introduced)."""

    fixed: int
    introduced: int

    @property
    def net(self) -> int:
        return self.fixed - self.introduced


@dataclass
class Candidate:
    """A candidate of a step: its name, its sequence, and its numbers."""

    name: str
    fasta: Path | None
    busco: Busco | None = None
    qv: float | None = None
    stats: dict[str, float] = field(default_factory=dict)
    kmers: KmerChange | None = None
    layout: Layout | None = None

    @property
    def contigs(self) -> float | None:
        return self.stats.get("contigs")

    @property
    def contig_n50(self) -> float | None:
        return self.stats.get("contig_n50")

    @property
    def total_length(self) -> float | None:
        return self.stats.get("total_length")


@dataclass(frozen=True)
class Choice:
    """The candidate kept, and why."""

    kept: Candidate
    reason: str


def read_busco(path: Path) -> Busco:
    """A BUSCO short summary (its .txt or .json), or compleasm's summary.txt.

    Raises
    ------
    ValueError
        When the file holds neither summary.
    """
    text = path.read_text(encoding="utf-8")
    found = _BUSCO_LINE.search(text)
    if found:
        values = found.groupdict()
        return Busco(
            complete=float(values["complete"]),
            single=float(values["single"]),
            duplicated=float(values["duplicated"]),
            fragmented=float(values["fragmented"]),
            missing=float(values["missing"]),
            n=int(values["n"]),
        )
    classes = {m["key"]: float(m["value"]) for m in _COMPLEASM_LINE.finditer(text)}
    if {"S", "D", "F", "M", "N"} <= classes.keys():
        return Busco(
            complete=classes["S"] + classes["D"],
            single=classes["S"],
            duplicated=classes["D"],
            fragmented=classes["F"] + classes.get("I", 0.0),
            missing=classes["M"],
            n=int(classes["N"]),
        )
    raise ValueError(f"{path}: neither a BUSCO nor a compleasm summary")


def read_qv(path: Path) -> float:
    """The QV of the first assembly of Merqury's ``.qv`` file.

    Its columns: the assembly, its k-mers found in it alone, its k-mers, the QV
    and the error rate. A QV of ``inf`` (no error found) is kept as infinite.

    Raises
    ------
    ValueError
        When the file has no line with a QV.
    """
    for line in path.read_text(encoding="utf-8").splitlines():
        cells = line.split("\t")
        if len(cells) >= 4:
            try:
                return float(cells[3])
            except ValueError:
                continue
    raise ValueError(f"{path}: no QV in this Merqury file")


def read_kmer_change(path: Path) -> KmerChange:
    """The k-mers a polishing changed (``MERYL_CHANGES``): a header line, then
    the ``fixed`` and ``introduced`` counts.

    Raises
    ------
    ValueError
        When the file lacks either count, or one is not a whole number.
    """
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows or not {"fixed", "introduced"} <= set(rows[0]):
        raise ValueError(f"{path}: no fixed and introduced k-mer counts")
    try:
        return KmerChange(int(rows[0]["fixed"]), int(rows[0]["introduced"]))
    except ValueError as error:
        raise ValueError(f"{path}: the k-mer counts are not whole numbers") from error


#: gfastats' names for the numbers the rules and the table use.
_GFASTATS_KEYS = {
    "# contigs": "contigs",
    "contig n50": "contig_n50",
    "total contig length": "total_length",
    "largest contig": "largest_contig",
    "gc content %": "gc_percent",
    "# gaps": "gaps",
    "# scaffolds": "scaffolds",
    "scaffold n50": "scaffold_n50",
}


def read_gfastats(path: Path) -> dict[str, float]:
    """gfastats' summary, tabular or not: the numbers the table uses, by name."""
    stats: dict[str, float] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        key, separator, value = line.partition("\t")
        if not separator:
            key, separator, value = line.partition(":")
        name = _GFASTATS_KEYS.get(key.strip().lower())
        if name is None:
            continue
        try:
            stats[name] = float(value.strip())
        except ValueError:
            logger.debug("%s: %r is not a number", path, value)
    return stats


@dataclass
class Layout:
    """A scaffolding candidate's genome, as ``plexembler finalize`` wrote it:
    its nuclear sequences' lengths, its chromosomes, the verdict on each join
    inside each sequence, and its telomeres (``both``, ``left``, ``right`` or
    ``none``)."""

    lengths: dict[str, int] = field(default_factory=dict)
    chromosomes: list[str] = field(default_factory=list)
    joins: dict[str, list[str]] = field(default_factory=dict)
    telomeres: dict[str, str] = field(default_factory=dict)

    def verdicts(self) -> list[str]:
        return [verdict for joins in self.joins.values() for verdict in joins]

    @property
    def unsupported(self) -> int:
        return self.verdicts().count("unsupported")

    @property
    def t2t(self) -> int:
        """Its chromosomes with a telomere at each end, each join in them supported."""
        return sum(
            self.telomeres.get(name) == "both"
            and all(v == "supported" for v in self.joins.get(name, []))
            for name in self.chromosomes
        )

    def long(self, min_chromosome: int) -> int:
        return sum(length >= min_chromosome for length in self.lengths.values())

    @property
    def n50(self) -> int:
        lengths = sorted(self.lengths.values(), reverse=True)
        half, total = sum(lengths) / 2, 0
        for length in lengths:
            total += length
            if total >= half:
                return length
        return 0


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_layout(
    names: Path, agp: Path | None, telomeres: Path | None, joins: Path | None
) -> Layout:
    """A candidate's genome: its table of names, and its AGP (in the new
    names), telomeres and the scaffolder's joins scored, each optional.

    A join of the AGP is two consecutive pieces of one sequence; its verdict is
    the joins table's for those two contigs (``NA`` when it has none).
    """
    layout = Layout()
    for row in _rows(names):
        if row["role"] == "organelle":
            continue
        layout.lengths[row["name"]] = int(row["length_bp"])
        if row["role"] == "chromosome":
            layout.chromosomes.append(row["name"])
    verdicts: dict[tuple[str, str], str] = {}
    if joins is not None:
        for row in _rows(joins):
            pair = (row["left_contig"], row["right_contig"])
            verdicts[pair] = verdicts[pair[::-1]] = row["verdict"]
    if agp is not None:
        pieces: dict[str, list[str]] = {}
        with agp.open(encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if line.startswith("#") or len(fields) < 9 or fields[4] in ("N", "U"):
                    continue
                pieces.setdefault(fields[0], []).append(fields[5])
        for name, contigs in pieces.items():
            layout.joins[name] = [
                verdicts.get((left, right), "NA")
                for left, right in itertools.pairwise(contigs)
            ]
    if telomeres is not None:
        for row in _rows(telomeres):
            layout.telomeres[row["sequence"]] = row["telomeres"]
    return layout


def _cell_path(cell: str, folder: Path) -> Path | None:
    cell = cell.strip()
    if cell in _EMPTY:
        return None
    path = Path(cell)
    return path if path.is_absolute() else folder / path


def read_candidates(table: Path) -> list[Candidate]:
    """The candidates of a table: ``candidate``, ``fasta``, and their checks.

    The columns ``busco``, ``qv``, ``stats`` and ``kmers`` name a candidate's
    BUSCO summary, Merqury QV, gfastats summary and the k-mers it changed
    (polishing), and ``names``, ``agp``, ``telomeres`` and ``joins`` a
    scaffolding candidate's genome (``read_layout``); each may be empty, ``NA``
    or missing. A relative path is read from the table's folder.

    Raises
    ------
    ValueError
        When the table lacks a column it needs, names a candidate twice, or has
        none.
    """
    folder = table.parent
    candidates: list[Candidate] = []
    with table.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or [])
        missing = {"candidate"} - fields or (
            {"fasta"} - fields if "names" not in fields else set()
        )
        if missing:
            raise ValueError(f"{table}: no column {', '.join(sorted(missing))}")
        for row in reader:
            name = row["candidate"].strip()
            if any(c.name == name for c in candidates):
                raise ValueError(f"{table}: the candidate {name!r} is there twice")
            fasta = _cell_path(row.get("fasta") or "", folder)
            if fasta is None and _cell_path(row.get("names") or "", folder) is None:
                raise ValueError(f"{table}: the candidate {name!r} has no sequence")
            candidate = Candidate(name, fasta)
            if busco := _cell_path(row.get("busco") or "", folder):
                candidate.busco = read_busco(busco)
            if qv := _cell_path(row.get("qv") or "", folder):
                candidate.qv = read_qv(qv)
            if stats := _cell_path(row.get("stats") or "", folder):
                candidate.stats = read_gfastats(stats)
            if kmers := _cell_path(row.get("kmers") or "", folder):
                candidate.kmers = read_kmer_change(kmers)
            if names := _cell_path(row.get("names") or "", folder):
                candidate.layout = read_layout(
                    names,
                    _cell_path(row.get("agp") or "", folder),
                    _cell_path(row.get("telomeres") or "", folder),
                    _cell_path(row.get("joins") or "", folder),
                )
            candidates.append(candidate)
    if not candidates:
        raise ValueError(f"{table}: no candidate")
    return candidates


def _narrow(
    candidates: list[Candidate],
    value: Callable[[Candidate], float | None],
    tolerance: float,
) -> list[Candidate]:
    """The candidates within ``tolerance`` of the best by ``value``; all of them
    when one lacks the value, which then decides nothing."""
    values = [value(c) for c in candidates]
    if any(v is None for v in values):
        return candidates
    best = max(v for v in values if v is not None)
    if math.isinf(best):
        return [c for c, v in zip(candidates, values, strict=True) if v == best]
    return [
        c
        for c, v in zip(candidates, values, strict=True)
        if v is not None and v >= best - tolerance
    ]


def choose_assembly(
    candidates: list[Candidate],
    keep: str | None = None,
    busco_tolerance: float = 0.5,
    qv_tolerance: float = 1.0,
) -> Choice:
    """The assembly kept, by the rules of the module's docstring.

    Parameters
    ----------
    candidates
        The species' candidates.
    keep
        A candidate named by the samplesheet, kept whatever its numbers.
    busco_tolerance
        Single-copy BUSCOs within this many points of the best are a tie.
    qv_tolerance
        QVs within this many units of the best are a tie.

    Raises
    ------
    ValueError
        When ``keep`` names no candidate.
    """
    if keep is not None:
        for candidate in candidates:
            if candidate.name == keep:
                return Choice(candidate, "named by the samplesheet")
        names = ", ".join(c.name for c in candidates)
        raise ValueError(f"no candidate {keep!r} to keep: the candidates are {names}")
    if len(candidates) == 1:
        return Choice(candidates[0], "the only candidate")

    rules: list[tuple[str, Callable[[Candidate], float | None], float]] = [
        (
            "the most single-copy complete BUSCOs",
            lambda c: c.busco.single if c.busco else None,
            busco_tolerance,
        ),
        ("the highest QV", lambda c: c.qv, qv_tolerance),
        ("the longest contig N50", lambda c: c.contig_n50, 0.0),
    ]
    left = candidates
    for reason, value, tolerance in rules:
        narrowed = _narrow(left, value, tolerance)
        if len(narrowed) == 1:
            return Choice(narrowed[0], reason)
        left = narrowed
    return Choice(left[0], "a tie on every rule: the first candidate")


def choose_polish(candidates: list[Candidate], qv_tolerance: float = 0.0) -> Choice:
    """The polishing kept, by the rule of the module's docstring: the one whose
    changed k-mers the held-out reads favour the most, if they favour one;
    without those numbers, one that beats the draft (the first candidate)'s
    QV by more than ``qv_tolerance``.

    Without k-mer counts or QVs to compare, the last polishing is kept: nothing
    says it hurt.
    """
    draft = candidates[0]
    if len(candidates) == 1:
        return Choice(draft, "the only candidate")
    polished = candidates[1:]
    changes = [(c, c.kmers) for c in polished if c.kmers is not None]
    if len(changes) == len(polished):
        best, change = max(
            changes, key=lambda pair: (pair[1].net, -candidates.index(pair[0]))
        )
        if change.net > 0:
            return Choice(
                best,
                f"the held-out reads lack {change.fixed} of the draft's k-mers "
                f"it removed and {change.introduced} of those it made",
            )
        return Choice(
            draft,
            "no polishing removed more k-mers the held-out reads lack than it made",
        )
    if any(c.qv is None for c in candidates):
        return Choice(candidates[-1], "no QV to compare: the last polishing")
    best = max(candidates[1:], key=lambda c: (c.qv, -candidates.index(c)))
    if (
        best.qv is not None
        and draft.qv is not None
        and best.qv > draft.qv + qv_tolerance
    ):
        return Choice(best, "a higher QV than the draft's")
    return Choice(draft, "no polishing raised the QV")


def _fewest(
    candidates: list[Candidate], value: Callable[[Candidate], float]
) -> list[Candidate]:
    best = min(value(c) for c in candidates)
    return [c for c in candidates if value(c) == best]


def choose_scaffold(
    candidates: list[Candidate],
    keep: str | None = None,
    n_chromosomes: int | None = None,
    min_chromosome: int = 100_000,
) -> Choice:
    """The scaffolding kept, by the rules of the module's docstring.

    Raises
    ------
    ValueError
        When ``keep`` names no candidate, or a candidate has no genome's table.
    """
    for candidate in candidates:
        if candidate.layout is None:
            raise ValueError(f"the candidate {candidate.name!r} has no table of names")
    if keep is not None:
        return choose_assembly(candidates, keep)
    if len(candidates) == 1:
        return Choice(candidates[0], "the only candidate")

    def layout(candidate: Candidate) -> Layout:
        return cast(Layout, candidate.layout)

    left = [c for c in candidates if layout(c).unsupported == 0] or candidates
    if len(left) == 1:
        return Choice(left[0], "no unsupported join")
    rules: list[tuple[str, Callable[[Candidate], float]]] = [
        (
            "the most chromosomes telomere to telomere, their joins supported",
            lambda c: -layout(c).t2t,
        ),
    ]
    if n_chromosomes is not None:
        rules.append(
            (
                f"its scaffolds of {min_chromosome} bases or more nearest "
                f"n_chromosomes ({n_chromosomes})",
                lambda c: abs(layout(c).long(min_chromosome) - n_chromosomes),
            )
        )
    rules.append(("the longest scaffold N50", lambda c: -layout(c).n50))
    for reason, value in rules:
        left = _fewest(left, value)
        if len(left) == 1:
            return Choice(left[0], reason)
    return Choice(left[0], "a tie on every rule: the first candidate")


def copy_sequence(source: Path, output: Path) -> None:
    """Copy a FASTA to ``output``, gzipped when its name ends in .gz."""
    output.parent.mkdir(parents=True, exist_ok=True)
    gzipped_in = source.suffix == ".gz"
    gzipped_out = output.suffix == ".gz"
    if gzipped_in == gzipped_out:
        shutil.copyfile(source, output)
        return
    opener_in = gzip.open if gzipped_in else open
    opener_out = gzip.open if gzipped_out else open
    with opener_in(source, "rb") as reading, opener_out(output, "wb") as writing:
        shutil.copyfileobj(reading, writing)


def _number(value: float | int | None, digits: int = 2) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float) and math.isinf(value):
        return "inf"
    if isinstance(value, float) and value.is_integer() and digits == 0:
        return str(int(value))
    return f"{value:.{digits}f}" if digits else str(int(value))


#: The table's columns: its header, and how a candidate fills it.
COLUMNS: list[tuple[str, Callable[[Candidate], str]]] = [
    ("busco_complete", lambda c: _number(c.busco.complete if c.busco else None, 1)),
    ("busco_single", lambda c: _number(c.busco.single if c.busco else None, 1)),
    (
        "busco_duplicated",
        lambda c: _number(c.busco.duplicated if c.busco else None, 1),
    ),
    (
        "busco_fragmented",
        lambda c: _number(c.busco.fragmented if c.busco else None, 1),
    ),
    ("busco_missing", lambda c: _number(c.busco.missing if c.busco else None, 1)),
    ("busco_n", lambda c: _number(c.busco.n if c.busco else None, 0)),
    ("qv", lambda c: _number(c.qv, 2)),
    ("contigs", lambda c: _number(c.contigs, 0)),
    ("contig_n50", lambda c: _number(c.contig_n50, 0)),
    ("total_length", lambda c: _number(c.total_length, 0)),
    ("kmers_fixed", lambda c: _number(c.kmers.fixed if c.kmers else None, 0)),
    (
        "kmers_introduced",
        lambda c: _number(c.kmers.introduced if c.kmers else None, 0),
    ),
]


def scaffold_columns(
    min_chromosome: int, n_chromosomes: int | None
) -> list[tuple[str, Callable[[Candidate], str]]]:
    """The scaffolding step's columns: each candidate's genome."""

    def of(value: Callable[[Layout], float | int]) -> Callable[[Candidate], str]:
        return lambda c: _number(value(c.layout), 0) if c.layout else "NA"

    return [
        ("sequences", of(lambda g: len(g.lengths))),
        ("chromosomes", of(lambda g: len(g.chromosomes))),
        ("long_scaffolds", of(lambda g: g.long(min_chromosome))),
        ("n_chromosomes", lambda _c: _number(n_chromosomes, 0)),
        ("t2t", of(lambda g: g.t2t)),
        ("joins", of(lambda g: len(g.verdicts()))),
        ("unsupported_joins", of(lambda g: g.unsupported)),
        ("thin_joins", of(lambda g: g.verdicts().count("thin"))),
        ("scaffold_n50", of(lambda g: g.n50)),
        ("total_length", of(lambda g: sum(g.lengths.values()))),
    ]


def write_selection(
    candidates: Iterable[Candidate],
    choice: Choice,
    table: Path,
    columns: list[tuple[str, Callable[[Candidate], str]]] | None = None,
) -> None:
    """The table of candidates: their numbers, the one kept and why."""
    columns = COLUMNS if columns is None else columns
    with table.open("w", encoding="utf-8") as sink:
        header = ["candidate", "kept", *(name for name, _ in columns), "reason"]
        sink.write("\t".join(header) + "\n")
        for candidate in candidates:
            kept = candidate is choice.kept
            cells = [candidate.name, "yes" if kept else "no"]
            cells += [fill(candidate) for _, fill in columns]
            cells.append(choice.reason if kept else "")
            sink.write("\t".join(cells) + "\n")


def write_multiqc(
    candidates: Iterable[Candidate],
    choice: Choice,
    species: str,
    step: str,
    table: Path,
    min_chromosome: int = 100_000,
) -> None:
    """MultiQC's custom content: a row per candidate, ``<species>_<candidate>``.

    Every species' file has the same section ID, so that MultiQC makes one
    table of every species' candidates.
    """
    lines = [
        f"# id: 'plexembler_{step}_selection'",
        f"# section_name: 'Candidates: {step}'",
        f"# description: 'The {step} candidates of each species, their checks, "
        "and the one plexembler kept (plexembler select).'",
        "# plot_type: 'table'",
        "# pconfig:",
        f"#     id: 'plexembler_{step}_selection_table'",
        "#     namespace: 'plexembler'",
    ]
    if step == "scaffold":
        lines.append(
            "Sample\tKept\tChromosome-length scaffolds\tT2T\tJoins\tThin joins\tScaffold N50"
        )
        for c in candidates:
            g = cast(Layout, c.layout)
            lines.append(
                f"{species}_{c.name}\t{'yes' if c is choice.kept else 'no'}\t"
                f"{g.long(min_chromosome)}\t{g.t2t}\t{len(g.verdicts())}\t"
                f"{g.verdicts().count('thin')}\t{g.n50}"
            )
        table.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return
    lines.append(
        "Sample\tKept\tBUSCO single (%)\tBUSCO duplicated (%)\tQV\tContigs\tContig N50"
        "\tK-mers fixed\tK-mers introduced"
    )
    for c in candidates:
        lines.append(
            "\t".join(
                [
                    f"{species}_{c.name}",
                    "yes" if c is choice.kept else "no",
                    _number(c.busco.single if c.busco else None, 1),
                    _number(c.busco.duplicated if c.busco else None, 1),
                    _number(c.qv, 2),
                    _number(c.contigs, 0),
                    _number(c.contig_n50, 0),
                    _number(c.kmers.fixed if c.kmers else None, 0),
                    _number(c.kmers.introduced if c.kmers else None, 0),
                ]
            )
        )
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")


def output_paths(outdir: Path, prefix: str, step: str) -> dict[str, Path]:
    """The paths ``plexembler select`` writes, by what they hold: the kept
    sequence, but for the scaffolding step, whose kept genome is finished
    again by ``plexembler finalize``."""
    paths = {
        "fasta": outdir / f"{prefix}.{step}.fa.gz",
        "table": outdir / f"{prefix}.{step}.selection.tsv",
        "multiqc": outdir / f"{prefix}.{step}_selection_mqc.tsv",
    }
    if step == "scaffold":
        del paths["fasta"]
    return paths


def select(
    table: Path,
    outdir: Path,
    prefix: str,
    step: str = "assembly",
    keep: str | None = None,
    busco_tolerance: float = 0.5,
    qv_tolerance: float = 1.0,
    n_chromosomes: int | None = None,
    min_chromosome: int = 100_000,
) -> Choice:
    """Read a step's candidates, keep one, and write the outputs.

    Returns
    -------
    Choice
        The candidate kept, and why.

    Raises
    ------
    ValueError
        When the step has no rules, or the table or ``keep`` is wrong.
    """
    if step not in STEPS:
        raise ValueError(f"no rules for the step {step!r}: {', '.join(STEPS)}")
    candidates = read_candidates(table)
    paths = output_paths(outdir, prefix, step)
    if step == "scaffold":
        choice = choose_scaffold(candidates, keep, n_chromosomes, min_chromosome)
        columns = scaffold_columns(min_chromosome, n_chromosomes)
        write_selection(candidates, choice, paths["table"], columns)
        write_multiqc(
            candidates, choice, prefix, step, paths["multiqc"], min_chromosome
        )
        for candidate in candidates:
            genome = cast(Layout, candidate.layout)
            logger.info(
                "%s: %d sequences, %d of %d bases or more (n_chromosomes %s); "
                "%d T2T, their joins supported; %d joins, %d unsupported, %d "
                "thin; scaffold N50 %d",
                candidate.name,
                len(genome.lengths),
                genome.long(min_chromosome),
                min_chromosome,
                _number(n_chromosomes, 0),
                genome.t2t,
                len(genome.verdicts()),
                genome.unsupported,
                genome.verdicts().count("thin"),
                genome.n50,
            )
        logger.info("Kept %s for %s: %s", choice.kept.name, prefix, choice.reason)
        found = cast(Layout, choice.kept.layout).long(min_chromosome)
        if n_chromosomes is not None and found != n_chromosomes:
            logger.warning(
                "%s: %d scaffolds of %d bases or more, where n_chromosomes is %d",
                prefix,
                found,
                min_chromosome,
                n_chromosomes,
            )
        return choice
    if step == "polish":
        choice = choose_polish(candidates, qv_tolerance)
    else:
        choice = choose_assembly(candidates, keep, busco_tolerance, qv_tolerance)
    if choice.kept.fasta is None:
        raise ValueError(f"the candidate {choice.kept.name!r} kept has no sequence")
    copy_sequence(choice.kept.fasta, paths["fasta"])
    write_selection(candidates, choice, paths["table"])
    write_multiqc(candidates, choice, prefix, step, paths["multiqc"])
    for candidate in candidates:
        logger.info(
            "%s: BUSCO single %s %%, QV %s, contig N50 %s, k-mers fixed %s, "
            "introduced %s",
            candidate.name,
            _number(candidate.busco.single if candidate.busco else None, 1),
            _number(candidate.qv, 2),
            _number(candidate.contig_n50, 0),
            _number(candidate.kmers.fixed if candidate.kmers else None, 0),
            _number(candidate.kmers.introduced if candidate.kmers else None, 0),
        )
    logger.info("Kept %s for %s: %s", choice.kept.name, prefix, choice.reason)
    return choice
