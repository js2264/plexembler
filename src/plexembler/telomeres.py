"""Each sequence's telomeres: the species' telomeric repeat at its ends, and inside.

``plexembler telomeres`` finds the tracts of a species' telomeric repeat in a
FASTA, its contigs or its genome (docs/plan.md, M3):

- **The repeat**, given (the samplesheet's ``telomere_repeat``), or chosen
  among the candidates ``tidk explore`` found near the sequences' ends and a
  few ``KNOWN`` ones: the one whose tracts sit at the most ends, pointing
  outwards (below), at least ``MIN_ENDS`` of them and ``ORIENTED`` times as
  many as point inwards. A repeat of the sequences' ends that is not a
  telomere (a satellite, a subtelomeric array) points both ways; tidk's first
  candidate is often one: on the benchmark's references, ``AATAGAT`` for
  *S. paradoxus*, where its telomere's ``ACACCCACACCC`` came second. And tidk
  counts exact runs of a unit: on nanopore reads' ends of *S. pombe*, whose
  telomere is GGTTACA(C)G1-8, its units ranked 180th and lower.
- **A tract**, scored on the repeat's 3-mers, those of every rotation of its
  unit: each position whose 3-mer is one of them adds 1, any other takes
  ``PENALTY`` away, and a tract is a stretch of the highest score, holding
  ``DIVERSITY`` of the repeat's 3-mers or more (a run of G alone is not a
  telomere). Irregular repeats keep their tracts whole: budding yeast's
  TG1-3, fission yeast's GGTTACA(C)G1-8, where a count of one exact unit (tidk
  search's) finds a few units in a 300-bp telomere and as many in the tracts
  between subtelomeric Y' elements.
- **Its orientation.** A telomere's G-rich strand runs 5' to 3' to the end of
  its chromosome: a sequence starts with the repeat's C-rich strand and ends
  with its G-rich one, whichever strand it was assembled on. A tract at an end
  the other way round is not a telomere. On nanopore reads of *S. cerevisiae*
  and *S. pombe*, 447 and 156 read ends carry a tract pointing outwards, 4 and
  0 one pointing inwards.
- **At each end**, the best tract that starts within ``--cap`` bases of it (an
  assembly's ragged end), ``--min-length`` bases long or more. A sequence with
  one at both ends is telomere to telomere (T2T).
- **Inside**, every other tract ``--min-length`` long or more: interstitial
  telomeric sequences, as yeasts hold between their subtelomeric repeats; and
  a G-rich tract followed within ``FUSION_GAP`` bases by a C-rich one, two
  chromosome ends joined (``fusion``), which a genome should not hold.

Its outputs, ``<prefix>.telomeres.tsv`` (a row per sequence),
``<prefix>.telomeres.bed`` (every tract), ``<prefix>.telomere_repeat.tsv``
(the candidates, and the one chosen) and ``<prefix>.telomeres_mqc.tsv``,
MultiQC's table.
"""

from __future__ import annotations

import gzip
import logging
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

logger = logging.getLogger(__name__)

#: The k-mers a tract is scored on.
K = 3
#: What a position whose 3-mer is not the repeat's takes from a tract's score:
#: a tract holds the repeat's 3-mers at 60 % of its positions or more.
PENALTY = 1.5
#: The share of the repeat's 3-mers a tract holds, at least.
DIVERSITY = 0.6
#: How far into a sequence's end its terminal tract is looked for, in bases.
END_WINDOW = 5_000
#: How much worse than its best a tract's score may fall before it is ended.
DROP = 60.0
#: The fewest ends a candidate repeat's tracts must sit at, pointing outwards,
#: and how many times the ends where they point inwards.
MIN_ENDS = 2
ORIENTED = 3.0
#: How many of tidk explore's candidates are tried: its counts of exact runs
#: rank an irregular telomere low, below the subtelomeres' repeats.
CANDIDATES = 50
#: Telomeric repeats tried besides tidk's: TTAGGG (most fungi, vertebrates),
#: TTTAGGG (plants), TTAGG (insects), budding yeast's TG1-3 (``TGTGGG``) and
#: fission yeast's GGTTACA(C)G1-8 (``GGTTACA``). Each is chosen, as tidk's
#: are, only where its tracts point outwards at the sequences' ends.
KNOWN = ("TTAGGG", "TTTAGGG", "TTAGG", "TGTGGG", "GGTTACA")
#: The farthest a G-rich tract and the C-rich one after it lie apart (a
#: scaffold's gap between them included) to be two ends joined.
FUSION_GAP = 1_000

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    """Each record of a FASTA, plain or gzipped: its name and its sequence."""
    opener = gzip.open if path.name.endswith(".gz") else open
    name: str | None = None
    chunks: list[str] = []
    with opener(path, "rt", encoding="ascii") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split(maxsplit=1)[0] if line[1:].strip() else ""
                chunks = []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        yield name, "".join(chunks)


def kmers(unit: str, k: int = K) -> frozenset[str]:
    """The k-mers of a unit repeated: those of every rotation of it."""
    unit = unit.upper()
    if not unit or set(unit) - set("ACGT"):
        raise ValueError(f"{unit!r}: a telomeric repeat is a sequence of A, C, G and T")
    tandem = unit * (k // len(unit) + 2)
    return frozenset(tandem[i : i + k] for i in range(len(unit)))


@dataclass(frozen=True)
class Repeat:
    """A telomeric repeat, by the strand that runs to a chromosome's end (its
    3-mers, ``end``) and the other (``start``, at a sequence's start)."""

    unit: str
    end: frozenset[str]
    start: frozenset[str]

    @classmethod
    def of(cls, unit: str) -> Repeat:
        end = kmers(unit)
        return cls(unit.upper(), end, frozenset(revcomp(k) for k in end))

    def reversed(self) -> Repeat:
        return Repeat(revcomp(self.unit), self.start, self.end)


@dataclass(frozen=True)
class Tract:
    """A tract of the repeat: where it lies (0-based, end excluded), and which
    of the repeat's strands it reads as on the sequence's (``+``, the strand
    that runs to a chromosome's end; ``-``, the other)."""

    start: int
    end: int
    strand: str

    @property
    def length(self) -> int:
        return self.end - self.start


def _scores(sequence: str, kset: frozenset[str]) -> list[float]:
    return [
        1.0 if sequence[i : i + K] in kset else -PENALTY
        for i in range(len(sequence) - K + 1)
    ]


class _Lazy:
    """A window's scores, computed as far as they are read."""

    def __init__(self, window: str, kset: frozenset[str]) -> None:
        self.window, self.kset = window, kset
        self.scores: list[float] = []
        self.length = max(0, len(window) - K + 1)

    def __getitem__(self, index: int) -> float:
        scores = self.scores
        while len(scores) <= index:
            at = len(scores)
            scores.append(1.0 if self.window[at : at + K] in self.kset else -PENALTY)
        return scores[index]


def _diverse(sequence: str, start: int, end: int, kset: frozenset[str]) -> bool:
    seen = {sequence[i : i + K] for i in range(start, max(start, end - K + 1))}
    return len(seen & kset) >= DIVERSITY * len(kset)


def terminal(sequence: str, kset: frozenset[str], cap: int) -> tuple[int, int]:
    """The best tract of ``kset``'s 3-mers that starts within ``cap`` bases of
    the sequence's start: its start and end, or ``(0, 0)``."""
    scores = _Lazy(sequence[:END_WINDOW], kset)
    best = (0, 0)
    best_score = 0.0
    for start in range(min(cap + 1, scores.length)):
        if scores[start] < 0:
            continue
        total = top = 0.0
        end = start
        for index in range(start, scores.length):
            total += scores[index]
            if total > top:
                top, end = total, index + K
            elif total < top - DROP:
                break
        if top > best_score:
            best, best_score = (start, end), top
    start, end = best
    if end and not _diverse(sequence, start, end, kset):
        return (0, 0)
    return best


def ends(sequence: str, repeat: Repeat, cap: int) -> tuple[Tract | None, Tract | None]:
    """The sequence's telomeres, at its start and at its end, pointing outwards:
    the repeat's start strand at its start, its end strand at its end."""
    start, end = terminal(sequence, repeat.start, cap)
    left = Tract(start, end, "-") if end else None
    start, end = terminal(revcomp(sequence[-END_WINDOW:]), repeat.start, cap)
    length = len(sequence)
    right = Tract(length - end, length - start, "+") if end else None
    return left, right


def segments(
    sequence: str, kset: frozenset[str], min_length: int
) -> list[tuple[int, int]]:
    """Every stretch of the highest score, ``min_length`` long or more, that
    holds enough of the repeat's 3-mers."""
    found: list[tuple[int, int]] = []
    total = top = 0.0
    start = end = 0
    for index, score in enumerate(_scores(sequence, kset)):
        if total <= 0:
            total, top, start, end = 0.0, 0.0, index, index
        total += score
        if total > top:
            top, end = total, index + K
        if total <= 0 or total < top - DROP:
            if top > 0 and end - start >= min_length:
                found.append((start, end))
            total = 0.0
    if (
        top > 0
        and end - start >= min_length
        and (not found or found[-1] != (start, end))
    ):
        found.append((start, end))
    return [s for s in found if _diverse(sequence, s[0], s[1], kset)]


@dataclass
class Telomeres:
    """A sequence's telomeres: at its start, at its end, and inside it."""

    name: str
    length: int
    left: Tract | None = None
    right: Tract | None = None
    internal: list[Tract] = field(default_factory=list)
    fusions: list[tuple[Tract, Tract]] = field(default_factory=list)

    @property
    def ends(self) -> str:
        if self.left and self.right:
            return "both"
        if self.left:
            return "left"
        return "right" if self.right else "none"


@dataclass
class Candidate:
    """A candidate repeat, where it came from, and the sequence ends where its
    tracts point outwards and inwards."""

    unit: str
    source: str
    outward: int = 0
    inward: int = 0
    chosen: bool = False

    @property
    def oriented(self) -> bool:
        return self.outward >= MIN_ENDS and self.outward >= ORIENTED * self.inward


def read_candidates(
    path: Path, top: int = CANDIDATES
) -> tuple[str | None, list[str] | None]:
    """The candidate repeats of a table: tidk explore's, the most frequent
    first; or plexembler telomeres' own ``telomere_repeat.tsv``, whose chosen
    repeat is given, and no other tried (``None``: none was chosen, none is
    looked for)."""
    with path.open(encoding="ascii") as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    if rows and rows[0][:2] == ["repeat", "source"]:
        chosen = [row[0] for row in rows[1:] if row[-1] == "yes"]
        return (chosen[0] if chosen else None), None
    units = [
        row[0].upper() for row in rows if row[0] and row[0] != "canonical_repeat_unit"
    ]
    return None, units[:top]


def tally(
    sequences: list[tuple[str, str]], unit: str, source: str, cap: int, min_length: int
) -> Candidate:
    """A candidate repeat's ends: those where its tracts point outwards, and
    inwards. A unit's strand is not known: it is turned to point outwards at
    more ends than inwards."""
    repeat = Repeat.of(unit)
    outward = inward = 0
    for _, sequence in sequences:
        for tract in ends(sequence, repeat, cap):
            outward += tract is not None and tract.length >= min_length
        for tract in ends(sequence, repeat.reversed(), cap):
            inward += tract is not None and tract.length >= min_length
    if inward > outward:
        return Candidate(revcomp(repeat.unit), source, inward, outward)
    return Candidate(repeat.unit, source, outward, inward)


def _family(unit: str) -> frozenset[str]:
    """A repeat's 3-mers on both strands: the same for its rotations and its
    reverse complement."""
    repeat = Repeat.of(unit)
    return repeat.end | repeat.start


def choose(
    sequences: list[tuple[str, str]],
    given: str | None,
    explored: list[str] | None,
    cap: int,
    min_length: int,
    source: str = "given",
) -> tuple[Repeat | None, list[Candidate]]:
    """The repeat, given or chosen; every candidate's tally.

    A repeat given is used, oriented as its tracts point. Otherwise tidk's
    candidates (``explored``) are tried in their order, then the ``KNOWN``
    repeats of another family, and the one with the most outward ends, at
    least ``MIN_ENDS`` and ``ORIENTED`` times its inward ones, is chosen.
    ``explored`` ``None``: no repeat is looked for.
    """
    if given:
        candidate = tally(sequences, given, source, cap, min_length)
        candidate.chosen = True
        if not candidate.oriented:
            logger.warning(
                "%s, the telomeric repeat given: its tracts point outwards at %d "
                "of the sequences' ends, inwards at %d",
                given.upper(),
                candidate.outward,
                candidate.inward,
            )
        return Repeat.of(candidate.unit), [candidate]
    if explored is None:
        logger.warning("no telomeric repeat: none was found on the contigs")
        return None, []
    units = [(unit, "tidk explore") for unit in explored]
    families = {_family(unit) for unit in explored}
    for unit in KNOWN:
        if _family(unit) not in families:
            units.append((unit, "known"))
            families.add(_family(unit))
    candidates = [tally(sequences, u, s, cap, min_length) for u, s in units]
    fit = [c for c in candidates if c.oriented]
    if not fit:
        logger.warning(
            "no telomeric repeat found at the sequences' ends: none of %d "
            "candidates (tidk explore's, and %s) points outwards at %d ends or "
            "more, %g times as many as inwards",
            len(candidates),
            ", ".join(KNOWN),
            MIN_ENDS,
            ORIENTED,
        )
        return None, candidates
    chosen = max(fit, key=lambda c: (c.outward, -candidates.index(c)))
    chosen.chosen = True
    logger.info(
        "the telomeric repeat: %s (%s, %d of %d candidates), its tracts outwards "
        "at %d ends, inwards at %d",
        chosen.unit,
        chosen.source,
        candidates.index(chosen) + 1,
        len(candidates),
        chosen.outward,
        chosen.inward,
    )
    return Repeat.of(chosen.unit), candidates


def find(
    sequence: str, name: str, repeat: Repeat, cap: int, min_length: int
) -> Telomeres:
    """A sequence's telomeres: at its ends, and inside it."""
    found = Telomeres(name, len(sequence))
    left, right = ends(sequence, repeat, cap)
    found.left = left if left and left.length >= min_length else None
    found.right = right if right and right.length >= min_length else None
    tracts = [Tract(s, e, "+") for s, e in segments(sequence, repeat.end, min_length)]
    tracts += [
        Tract(s, e, "-") for s, e in segments(sequence, repeat.start, min_length)
    ]
    for tract in sorted(tracts, key=lambda t: (t.start, t.end)):
        at_end = [t for t in (found.left, found.right) if t is not None]
        if any(tract.start < t.end and t.start < tract.end for t in at_end):
            continue
        found.internal.append(tract)
    for first, second in zip(found.internal, found.internal[1:], strict=False):
        if (
            first.strand == "+"
            and second.strand == "-"
            and second.start - first.end <= FUSION_GAP
        ):
            found.fusions.append((first, second))
    return found


def scan(
    fasta: Path,
    given: str | None = None,
    explored: list[str] | None = None,
    cap: int = 100,
    min_length: int = 50,
    source: str = "given",
) -> tuple[list[Telomeres], list[Candidate]]:
    """Each sequence's telomeres, and the candidate repeats' tallies."""
    sequences = list(read_fasta(fasta))
    repeat, candidates = choose(sequences, given, explored, cap, min_length, source)
    if repeat is None:
        return [
            Telomeres(name, len(sequence)) for name, sequence in sequences
        ], candidates
    found = [
        find(sequence, name, repeat, cap, min_length) for name, sequence in sequences
    ]
    logger.info(
        "%d sequences: %d with telomeres at both ends, %d at one; %d internal "
        "tracts, %d of them two ends joined",
        len(found),
        sum(t.ends == "both" for t in found),
        sum(t.ends in ("left", "right") for t in found),
        sum(len(t.internal) for t in found),
        sum(len(t.fusions) for t in found),
    )
    for telomeres in found:
        for first, second in telomeres.fusions:
            logger.warning(
                "%s: telomeres head to head at %d-%d and %d-%d, two chromosome "
                "ends joined",
                telomeres.name,
                first.start + 1,
                first.end,
                second.start + 1,
                second.end,
            )
    return found, candidates


def read_table(path: Path) -> dict[str, tuple[int, int, int]]:
    """``<prefix>.telomeres.tsv``: each sequence's length, and its telomeres'
    at its start and at its end, in bases (0: none)."""
    found: dict[str, tuple[int, int, int]] = {}
    with path.open(encoding="ascii") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        column = {name: index for index, name in enumerate(header)}
        for wanted in ("sequence", "length_bp", "left_bp", "right_bp"):
            if wanted not in column:
                raise ValueError(f"{path}: no column {wanted}")
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            found[cells[column["sequence"]]] = (
                int(cells[column["length_bp"]]),
                int(cells[column["left_bp"]]),
                int(cells[column["right_bp"]]),
            )
    return found


def write_outputs(
    found: list[Telomeres], candidates: list[Candidate], outdir: Path, prefix: str
) -> None:
    """The table of sequences, the tracts' BED, the candidates and MultiQC's table."""
    outdir.mkdir(parents=True, exist_ok=True)
    chosen = next((c.unit for c in candidates if c.chosen), "")
    with (outdir / f"{prefix}.telomeres.tsv").open("w", encoding="ascii") as sink:
        sink.write(
            "sequence\tlength_bp\tleft_bp\tright_bp\ttelomeres\tinternal\tfusions\n"
        )
        for t in found:
            sink.write(
                f"{t.name}\t{t.length}\t{t.left.length if t.left else 0}\t"
                f"{t.right.length if t.right else 0}\t{t.ends}\t{len(t.internal)}\t"
                f"{len(t.fusions)}\n"
            )
    with (outdir / f"{prefix}.telomeres.bed").open("w", encoding="ascii") as sink:
        for t in found:
            fused = {id(tract) for pair in t.fusions for tract in pair}
            rows = [(t.left, "start"), (t.right, "end")] + [
                (tract, "fusion" if id(tract) in fused else "internal")
                for tract in t.internal
            ]
            for tract, kind in sorted(
                ((x, k) for x, k in rows if x is not None), key=lambda row: row[0].start
            ):
                sink.write(
                    f"{t.name}\t{tract.start}\t{tract.end}\ttelomere_{kind}\t"
                    f"{min(1000, tract.length)}\t{tract.strand}\n"
                )
    with (outdir / f"{prefix}.telomere_repeat.tsv").open("w", encoding="ascii") as sink:
        sink.write("repeat\tsource\toutward_ends\tinward_ends\tchosen\n")
        for c in candidates:
            sink.write(
                f"{c.unit}\t{c.source}\t{c.outward}\t{c.inward}\t{'yes' if c.chosen else 'no'}\n"
            )
    with (outdir / f"{prefix}.telomeres_mqc.tsv").open("w", encoding="ascii") as sink:
        sink.write(
            "# id: plexembler_telomeres\n"
            "# section_name: Telomeres\n"
            "# description: each sequence's telomeric tracts, at its ends and inside it "
            "(plexembler telomeres)\n"
            "# plot_type: table\n"
            "Sample\tRepeat\tSequences\tBoth ends\tOne end\tInternal tracts\tEnds joined\n"
            f"{prefix}\t{chosen or 'NA'}\t{len(found)}\t"
            f"{sum(t.ends == 'both' for t in found)}\t"
            f"{sum(t.ends in ('left', 'right') for t in found)}\t"
            f"{sum(len(t.internal) for t in found)}\t{sum(len(t.fusions) for t in found)}\n"
        )
