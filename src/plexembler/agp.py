"""A scaffolder's layout as an AGP, and its scaffolds, checked against the contigs.

``plexembler agp`` reads a layout of a species' contigs (docs/plan.md, M3):

- **instaGRAAL's** ``info_frags.txt`` (``final_info_frags.txt``), until
  instaGRAAL writes an AGP of its own (T4): a ``>`` line per new scaffold,
  then a row per restriction fragment, its contig, its ID, its orientation (1
  or -1), and its start and end in the contig (0-based, end excluded, as
  instaGRAAL takes them from the contig). The fragments of one contig that
  follow each other along it, the same way round, are one component of the
  AGP, and a gap of ``--gap`` bases joins two components (``N``,
  ``scaffold``, ``yes``, ``proximity_ligation``);
- **or an AGP**: YaHS's, a curated one (PretextView's, Juicebox's).

and checks it against the contigs: each component's contig among them, its
part within the contig, no part of a contig in two components, and each
scaffold's lines one after the other, its components as long as their parts.
A part of a contig the layout leaves out (instaGRAAL drops the fragments it
cannot place) is its own sequence at the end, unplaced, which the log counts:
no base of the contigs is lost. It writes the layout as an AGP
(``<prefix>.agp``) and the scaffolds it lays out (``<prefix>.fa.gz``),
whose names ``plexembler finalize`` takes as they are.
"""

from __future__ import annotations

import gzip
import logging
from dataclasses import dataclass, field
from pathlib import Path

from .junctions import open_text

logger = logging.getLogger(__name__)

#: The bases a FASTA line holds.
LINE_WIDTH = 80
#: The complement of each base.
COMPLEMENT = str.maketrans(
    "ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb"
)


@dataclass
class Part:
    """A part of a contig (0-based, end excluded), the way round it lies."""

    contig: str
    start: int
    end: int
    orientation: str = "+"

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass
class Scaffold:
    """A scaffold: its parts, each followed by the gap after it (0 for none)."""

    name: str
    parts: list[Part] = field(default_factory=list)
    gaps: list[int] = field(default_factory=list)

    @property
    def length(self) -> int:
        return sum(p.length for p in self.parts) + sum(self.gaps)


def read_fasta(path: Path) -> dict[str, str]:
    """A FASTA's sequences, by their names."""
    sequences: dict[str, list[str]] = {}
    name = None
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in sequences:
                    raise ValueError(f"{path}: two sequences named {name}")
                sequences[name] = []
            elif name is None:
                if line.strip():
                    raise ValueError(f"{path}: not a FASTA")
            else:
                sequences[name].append(line.strip())
    if not sequences:
        raise ValueError(f"{path}: no sequence")
    return {n: "".join(chunks) for n, chunks in sequences.items()}


def is_info_frags(path: Path) -> bool:
    """Whether the layout is instaGRAAL's info_frags (a ``>`` line first)."""
    with open_text(path) as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                return line.startswith(">")
    return False


def read_info_frags(path: Path, gap: int) -> list[Scaffold]:
    """instaGRAAL's layout: each new scaffold's fragments, those of a contig
    that follow each other along it the same way round merged."""
    scaffolds: list[Scaffold] = []
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("init_contig"):
                continue
            if line.startswith(">"):
                scaffolds.append(Scaffold(line[1:].strip()))
                continue
            fields = line.rstrip("\n").split("\t")
            if not scaffolds or len(fields) != 5:
                raise ValueError(f"{path}, line {number}: not instaGRAAL's info_frags")
            contig, _fragment, orientation, start, end = fields
            if orientation not in ("1", "-1"):
                raise ValueError(
                    f"{path}, line {number}: an orientation of {orientation}"
                )
            part = Part(
                contig, int(start), int(end), "+" if orientation == "1" else "-"
            )
            if part.start >= part.end:
                raise ValueError(
                    f"{path}, line {number}: a fragment ending at its start"
                )
            scaffold = scaffolds[-1]
            last = scaffold.parts[-1] if scaffold.parts else None
            follows = (
                last is not None
                and last.contig == contig
                and last.orientation == part.orientation
                and (
                    last.end == part.start
                    if part.orientation == "+"
                    else last.start == part.end
                )
            )
            if follows and last is not None:
                if part.orientation == "+":
                    last.end = part.end
                else:
                    last.start = part.start
                continue
            if scaffold.parts:
                scaffold.gaps[-1] = gap
            scaffold.parts.append(part)
            scaffold.gaps.append(0)
    return [s for s in scaffolds if s.parts]


def read_agp(path: Path) -> list[Scaffold]:
    """An AGP's scaffolds, each line checked to follow the one before."""
    scaffolds: dict[str, Scaffold] = {}
    ends: dict[str, int] = {}
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                raise ValueError(
                    f"{path}, line {number}: an AGP line of {len(fields)} columns"
                )
            name, start, end = fields[0], int(fields[1]), int(fields[2])
            if start != ends.get(name, 0) + 1 or end < start:
                raise ValueError(
                    f"{path}, line {number}: {name} from {start} to {end}, after "
                    f"{ends.get(name, 0)}"
                )
            ends[name] = end
            scaffold = scaffolds.setdefault(name, Scaffold(name))
            if fields[4] in ("N", "U"):
                if not scaffold.parts:
                    raise ValueError(f"{path}, line {number}: {name} starts with a gap")
                scaffold.gaps[-1] += end - start + 1
                continue
            part = Part(fields[5], int(fields[6]) - 1, int(fields[7]), fields[8])
            if part.length != end - start + 1:
                raise ValueError(
                    f"{path}, line {number}: {part.contig}:{fields[6]}-{fields[7]} is "
                    f"{part.length} bases long, where {name} gives it {end - start + 1}"
                )
            if part.orientation not in ("+", "-"):
                raise ValueError(
                    f"{path}, line {number}: an orientation of {part.orientation}"
                )
            scaffold.parts.append(part)
            scaffold.gaps.append(0)
    return list(scaffolds.values())


def check(scaffolds: list[Scaffold], contigs: dict[str, str]) -> list[Part]:
    """The layout against the contigs: each part within its contig, none in
    two places. Returns the parts of the contigs it leaves out, contig by
    contig, in the contigs' order.

    Raises
    ------
    ValueError
        When a part's contig is not among the contigs, a part runs past its
        contig's end, or two parts overlap.
    """
    used: dict[str, list[tuple[int, int, str]]] = {}
    for scaffold in scaffolds:
        for part in scaffold.parts:
            if part.contig not in contigs:
                raise ValueError(
                    f"{scaffold.name}: its part {part.contig} is not one of the contigs"
                )
            if part.start < 0 or part.end > len(contigs[part.contig]):
                raise ValueError(
                    f"{scaffold.name}: {part.contig}:{part.start + 1}-{part.end} runs "
                    f"past the contig's end, at {len(contigs[part.contig]):,}"
                )
            used.setdefault(part.contig, []).append(
                (part.start, part.end, scaffold.name)
            )
    left_out = []
    for contig, sequence in contigs.items():
        position = 0
        for start, end, scaffold in sorted(used.get(contig, [])):
            if start < position:
                raise ValueError(
                    f"{scaffold}: {contig}:{start + 1}-{end} overlaps another part of "
                    f"{contig}, to {position:,}"
                )
            if start > position:
                left_out.append(Part(contig, position, start))
            position = end
        if position < len(sequence):
            left_out.append(Part(contig, position, len(sequence)))
    return left_out


def sequence_of(part: Part, contigs: dict[str, str]) -> str:
    """A part's bases, the way round it lies."""
    bases = contigs[part.contig][part.start : part.end]
    return bases if part.orientation == "+" else bases.translate(COMPLEMENT)[::-1]


def write_outputs(
    scaffolds: list[Scaffold], contigs: dict[str, str], outdir: Path, prefix: str
) -> None:
    """The layout's AGP, and its scaffolds' FASTA, gzipped."""
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / f"{prefix}.agp").open("w", encoding="ascii") as sink:
        sink.write("##agp-version\t2.1\n")
        for scaffold in scaffolds:
            position, number = 0, 0
            for part, gap in zip(scaffold.parts, scaffold.gaps, strict=True):
                number += 1
                sink.write(
                    f"{scaffold.name}\t{position + 1}\t{position + part.length}\t{number}\tW\t"
                    f"{part.contig}\t{part.start + 1}\t{part.end}\t{part.orientation}\n"
                )
                position += part.length
                if gap:
                    number += 1
                    sink.write(
                        f"{scaffold.name}\t{position + 1}\t{position + gap}\t{number}\tN\t"
                        f"{gap}\tscaffold\tyes\tproximity_ligation\n"
                    )
                    position += gap
    with gzip.open(outdir / f"{prefix}.fa.gz", "wt", encoding="ascii") as sink:
        for scaffold in scaffolds:
            bases = "".join(
                sequence_of(part, contigs) + "N" * gap
                for part, gap in zip(scaffold.parts, scaffold.gaps, strict=True)
            )
            sink.write(f">{scaffold.name}\n")
            for start in range(0, len(bases), LINE_WIDTH):
                sink.write(bases[start : start + LINE_WIDTH] + "\n")


def lay_out(
    layout: Path, fasta: Path, gap: int
) -> tuple[list[Scaffold], dict[str, str]]:
    """The layout's scaffolds, checked against the contigs, the parts it
    leaves out each a scaffold of its own at the end; and the contigs."""
    contigs = read_fasta(fasta)
    scaffolds = (
        read_info_frags(layout, gap) if is_info_frags(layout) else read_agp(layout)
    )
    if not scaffolds:
        raise ValueError(f"{layout}: no scaffold")
    names = {s.name for s in scaffolds}
    left_out = check(scaffolds, contigs)
    for index, part in enumerate(left_out, 1):
        name = f"unplaced_{index}"
        while name in names:
            name = f"{name}_"
        scaffolds.append(Scaffold(name, [part], [0]))
    placed = sum(s.length for s in scaffolds[: len(scaffolds) - len(left_out)])
    logger.info(
        "%d scaffolds, %s bases (gaps included), from %d contigs",
        len(scaffolds) - len(left_out),
        f"{placed:,}",
        len(contigs),
    )
    if left_out:
        logger.warning(
            "%d parts of the contigs left out of the layout, %s bases: each its own "
            "sequence, unplaced",
            len(left_out),
            f"{sum(p.length for p in left_out):,}",
        )
    return scaffolds, contigs
