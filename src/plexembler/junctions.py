"""Each join of a species' scaffolds, scored by the Hi-C contacts across it.

A scaffolder joins two contigs when Hi-C pairs link their ends; a join it made
wrongly (a misjoin) has few pairs across it, fewer than the species' contact
decay says two neighbouring loci share. ``plexembler junctions`` scores each
join of an AGP (docs/plan.md, M3):

- the species' contact decay P(s), from the pairs whose mates lie in one
  contig, where no join can mislead it: the pairs at each distance (in
  logarithmic bins), over the pairs of positions that distance apart;
- for each join, the pairs across it, a mate within ``--window`` bases on each
  side, against those P(s) expects there; counted, both, on the positions whose
  mates' coverage, in bins of 1 kb, is half to twice the genome's mean. A repeat
  at a contig's end is left out: where no mate maps uniquely (its copies all
  assembled), the pairs see nothing, and where a collapsed repeat's mates all
  map (or another copy's reads, the assembly missing theirs), they see
  contacts that are not its own, which a scaffolder's misjoin often rests on;
- the join ``supported`` when their ratio is ``--min-ratio`` or more,
  ``unsupported`` below, ``thin`` when P(s) expects too few pairs to tell
  (``--min-expected``);
- and each contig of the join reversed, when it is at least two windows long:
  its far end's window against the other side's, as though it lay at the join.
  A join whose pairs fit another orientation ``FLIP_MARGIN`` times better is
  ``unsupported`` too: a contig laid the wrong way round, whose far end's
  pairs reach across the join, from as far as the contig is long, often
  enough to pass the ratio when the repeats at its ends leave only the
  window's far bins to count. And a join too thin to judge as laid (its
  window at the join all repeat) when another orientation fits
  ``FLIP_MARGIN`` times ``--min-ratio``, each contig it reverses
  ``FLIP_ALONE`` windows long or more: far enough for a true join's far end to
  fit its pairs far worse.
- with ``--telomeres``, the contigs' telomeres (``plexembler telomeres``): a
  join between two contig ends that each hold a telomere, pointing outwards,
  joins two chromosome ends, and is ``unsupported`` whatever its pairs. Near a
  chromosome's end, the coverage rule trusts few bins (subtelomeres that
  chromosomes share), so a join of two whole chromosomes end to end expects
  next to no pairs and is ``thin``: on a real pool, YaHS joined *S. pombe*'s
  chrI to its chrII so, and *S. cerevisiae*'s chrIX to its chrI, drawn by the
  contacts between telomeres the Rabl configuration makes.
- with ``--centromeres``, the scaffolds' centromeres (``plexembler
  centromeres`` on the same pairs and AGP): a scaffold holding two
  centromeres is two chromosomes joined, and the join between them
  likeliest their fusion (``fusion_rank``) is ``unsupported``, unless one
  there already is. A fusion's join lies between the two chromosomes' ends,
  where few pairs are expected and fewer seen; the joins inside a chromosome
  arm see about as many as expected.

The pairs are the species' deduplicated pairs on its genome (4DN pairs, from
pairtools), and the AGP the genome's (``plexembler finalize``). Or, with
``--contigs``, its pairs on the contigs the scaffolder laid out, and the
scaffolder's AGP: each mate is placed on its scaffold through the AGP, so that
the scaffolder's joins are scored before the genome is written, and those the
pairs do not support cut (``plexembler finalize --cut``).
"""

from __future__ import annotations

import bisect
import gzip
import itertools
import logging
import math
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, TextIO, cast

if TYPE_CHECKING:
    from .centromeres import Centromere

logger = logging.getLogger(__name__)

#: The decay's bins: ten a decade, from 10 bases.
BINS_PER_DECADE = 10
SMALLEST = 10
#: The bins, in bases, in which the mates on each side of a join are counted.
SEEN_BIN = 1_000
#: A bin's mates over those the genome's mean gives it, from which and up to
#: which its pairs count.
SEEN_COVERAGE = (0.5, 2.0)
#: How many times better than the join's ratio another orientation of its
#: contigs must fit (its own ratio) for the join to be unsupported.
FLIP_MARGIN = 2.0
#: How many windows long each contig another orientation reverses must be for
#: that orientation alone to judge a join too thin to judge as laid: its far
#: end far enough from the join that a true join's fits its pairs as a
#: neighbour's would not. At five windows, a true join's far end fits at 0.16
#: in a decay as slow as 1/s (0.31 at three windows, 0.62 at two), a reversed
#: contig's above 1.
FLIP_ALONE = 5


@dataclass
class Component:
    """A contig of a scaffold: where it lies in the scaffold (0-based, end
    excluded), its name, and the part of the contig it is (0-based, end
    excluded) and its orientation."""

    start: int
    end: int
    name: str
    contig_start: int = 0
    contig_end: int = 0
    orientation: str = "+"


@dataclass
class Junction:
    """A join between two consecutive contigs of a scaffold: its pairs across,
    those expected, and its verdict; the mates on each side, by bin of
    ``SEEN_BIN`` bases from the join, nearest first, and the pairs across by
    pair of bins; and the share of each side whose pairs count (0 to 1).

    And each contig at least two windows long, reversed: the mates in its far
    end's window (by bin from its far end), and the pairs across by pair of
    bins with the left contig reversed, the right or both; the
    orientation that fits best (``flip``, empty when none could be judged) and
    its pairs across and expected."""

    scaffold: str
    left: Component
    right: Component
    observed: int = 0
    expected: float = 0.0
    verdict: str = ""
    left_mates: list[int] = field(default_factory=list)
    right_mates: list[int] = field(default_factory=list)
    across: dict[tuple[int, int], int] = field(default_factory=dict)
    left_seen: float = 1.0
    right_seen: float = 1.0
    left_far_mates: list[int] = field(default_factory=list)
    right_far_mates: list[int] = field(default_factory=list)
    flipped_across: dict[str, dict[tuple[int, int], int]] = field(default_factory=dict)
    flip: str = ""
    flip_observed: int = 0
    flip_expected: float = 0.0
    left_telomere: int | None = None
    right_telomere: int | None = None
    #: Against its scaffold's centromeres: ``no``, ``between`` two of them,
    #: or ``cut``, the likeliest fusion between them; None without centromeres.
    centromeres: str | None = None

    @property
    def telomeres(self) -> bool:
        """A telomere on each side of the join: two chromosome ends joined."""
        return bool(self.left_telomere and self.right_telomere)

    @property
    def ratio(self) -> float:
        return self.observed / self.expected if self.expected else math.nan

    @property
    def flip_ratio(self) -> float:
        return (
            self.flip_observed / self.flip_expected if self.flip_expected else math.nan
        )


@dataclass
class Layout:
    """A genome's scaffolds, as their contigs."""

    components: dict[str, list[Component]] = field(default_factory=dict)

    def starts(self, scaffold: str) -> list[int]:
        return [c.start for c in self.components[scaffold]]


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return cast(TextIO, gzip.open(path, "rt", encoding="ascii"))
    return cast(TextIO, path.open(encoding="ascii"))


def read_agp(path: Path) -> Layout:
    """An AGP's scaffolds and their contigs, gaps left out."""
    layout = Layout()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                raise ValueError(f"{path}: an AGP line of {len(fields)} columns")
            if fields[4] in ("N", "U"):
                continue
            layout.components.setdefault(fields[0], []).append(
                Component(
                    int(fields[1]) - 1,
                    int(fields[2]),
                    fields[5],
                    int(fields[6]) - 1,
                    int(fields[7]),
                    fields[8],
                )
            )
    for components in layout.components.values():
        components.sort(key=lambda c: c.start)
    return layout


class Lift:
    """A position on a contig, placed on its scaffold through the AGP."""

    def __init__(self, layout: Layout) -> None:
        self.parts: dict[str, list[tuple[int, str, Component]]] = defaultdict(list)
        for scaffold, components in layout.components.items():
            for component in components:
                self.parts[component.name].append(
                    (component.contig_start, scaffold, component)
                )
        for parts in self.parts.values():
            parts.sort(key=lambda part: part[0])
        self.starts = {
            name: [p[0] for p in parts] for name, parts in self.parts.items()
        }

    def __call__(self, contig: str, position: int) -> tuple[str, int] | None:
        """The scaffold and the position there (0-based) of a contig's
        position, or None when no component of the AGP holds it."""
        parts = self.parts.get(contig)
        if parts is None:
            return None
        index = bisect.bisect_right(self.starts[contig], position) - 1
        if index < 0:
            return None
        _, scaffold, component = parts[index]
        if position >= component.contig_end:
            return None
        if component.orientation == "-":
            return scaffold, component.start + (component.contig_end - 1 - position)
        return scaffold, component.start + (position - component.contig_start)


def junctions(layout: Layout) -> list[Junction]:
    """Every join of the layout, scaffold by scaffold, in order."""
    found = []
    for scaffold, components in layout.components.items():
        for left, right in itertools.pairwise(components):
            found.append(Junction(scaffold, left, right))
    return found


def bin_of(distance: int) -> int:
    """A distance's bin: 0 below ``SMALLEST``, then ten a decade."""
    if distance < SMALLEST:
        return 0
    return 1 + int(BINS_PER_DECADE * math.log10(distance / SMALLEST))


def bin_edges(index: int) -> tuple[int, int]:
    """The distances of a bin, its first and one past its last."""
    if index == 0:
        return 0, SMALLEST
    low = math.ceil(SMALLEST * 10 ** ((index - 1) / BINS_PER_DECADE))
    high = math.ceil(SMALLEST * 10 ** (index / BINS_PER_DECADE))
    return low, max(high, low + 1)


def position_pairs_within(length: int, low: int, high: int) -> int:
    """The pairs of positions of a sequence ``length`` long, ``low`` to
    ``high - 1`` apart: the sum of ``length - s`` over those distances ``s``."""
    high = min(high, length)
    if high <= low:
        return 0
    count = high - low
    return count * length - (low + high - 1) * count // 2


@dataclass
class Decay:
    """The species' contact decay: pairs, and pairs of positions, by bin."""

    pairs: dict[int, int] = field(default_factory=lambda: defaultdict(int))
    positions: dict[int, int] = field(default_factory=lambda: defaultdict(int))

    def add_contig(self, length: int, longest: int) -> None:
        for index in range(bin_of(longest) + 1):
            low, high = bin_edges(index)
            self.positions[index] += position_pairs_within(length, low, high)

    def probability(self, distance: int) -> float:
        index = bin_of(distance)
        positions = self.positions.get(index, 0)
        return self.pairs.get(index, 0) / positions if positions else 0.0


def side_bins(length: int, size: int = SEEN_BIN) -> int:
    """The bins of a side of a join ``length`` bases long."""
    return -(-length // size)


def read_pairs(
    path: Path,
    layout: Layout,
    found: list[Junction],
    window: int,
    on_contigs: bool = False,
) -> tuple[Decay, int, int]:
    """The decay from the pairs within contigs; each join's pairs across, by
    pair of bins, and its mates on either side, by bin, in its two contigs'
    far windows too when they are two windows long. With ``on_contigs``, the
    pairs' chromosomes are the AGP's contigs, and each mate is placed on its
    scaffold first.

    Returns the decay, the number of pairs within scaffolds and the number of
    mates placed in the AGP's contigs.
    """
    lift = Lift(layout) if on_contigs else None
    decay = Decay()
    across: dict[tuple[str, int], Junction] = {}
    for junction in found:
        index = layout.components[junction.scaffold].index(junction.left)
        across[(junction.scaffold, index)] = junction
        left_length = junction.left.end - junction.left.start
        right_length = junction.right.end - junction.right.start
        junction.left_mates = [0] * side_bins(min(window, left_length))
        junction.right_mates = [0] * side_bins(min(window, right_length))
        if left_length >= 2 * window:
            junction.left_far_mates = [0] * side_bins(window)
            junction.flipped_across["left"] = {}
        if right_length >= 2 * window:
            junction.right_far_mates = [0] * side_bins(window)
            junction.flipped_across["right"] = {}
        if junction.left_far_mates and junction.right_far_mates:
            junction.flipped_across["both"] = {}
    starts = {name: layout.starts(name) for name in layout.components}
    read = 0
    placed = 0

    def see(chrom: str, pos: int) -> None:
        """A mate: counted in its contig, and beside each join it is near."""
        nonlocal placed
        if chrom not in starts:
            return
        components = layout.components[chrom]
        index = bisect.bisect_right(starts[chrom], pos) - 1
        if index < 0 or pos >= components[index].end:
            return
        placed += 1
        component = components[index]
        near_end = pos >= component.end - window
        near_start = pos < component.start + window
        if index + 1 < len(components):
            junction = across[(chrom, index)]
            if near_end:
                junction.left_mates[(component.end - 1 - pos) // SEEN_BIN] += 1
            if near_start and junction.left_far_mates:
                junction.left_far_mates[(pos - component.start) // SEEN_BIN] += 1
        if index > 0:
            junction = across[(chrom, index - 1)]
            if near_start:
                junction.right_mates[(pos - component.start) // SEEN_BIN] += 1
            if near_end and junction.right_far_mates:
                junction.right_far_mates[(component.end - 1 - pos) // SEEN_BIN] += 1

    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 6)
            if len(fields) < 5:
                continue
            chrom1, chrom2 = fields[1], fields[3]
            pos1, pos2 = int(fields[2]) - 1, int(fields[4]) - 1
            if lift is not None:
                one_place, two_place = lift(chrom1, pos1), lift(chrom2, pos2)
                if one_place is not None:
                    see(*one_place)
                if two_place is not None:
                    see(*two_place)
                if one_place is None or two_place is None:
                    continue
                (chrom1, pos1), (chrom2, pos2) = one_place, two_place
            else:
                see(chrom1, pos1)
                see(chrom2, pos2)
            if chrom1 != chrom2 or chrom1 not in starts:
                continue
            read += 1
            if pos2 < pos1:
                pos1, pos2 = pos2, pos1
            components = layout.components[chrom1]
            one = bisect.bisect_right(starts[chrom1], pos1) - 1
            two = bisect.bisect_right(starts[chrom1], pos2) - 1
            if one < 0 or pos1 >= components[one].end:
                continue  # in a gap
            if two < 0 or pos2 >= components[two].end:
                continue
            if one == two:
                decay.pairs[bin_of(pos2 - pos1)] += 1
            elif two == one + 1:
                count_across(across[(chrom1, one)], pos1, pos2, window)
    return decay, read, placed


def count_across(junction: Junction, pos1: int, pos2: int, window: int) -> None:
    """A pair across a join, its mates at ``pos1`` in the left contig and
    ``pos2`` in the right: by pair of bins, as the contigs lie, and with
    either or both reversed, where the pair is in those windows."""
    left, right = junction.left, junction.right
    lefts = {}
    if pos1 >= left.end - window:
        lefts[""] = (left.end - 1 - pos1) // SEEN_BIN
    if junction.left_far_mates and pos1 < left.start + window:
        lefts["left"] = (pos1 - left.start) // SEEN_BIN
    rights = {}
    if pos2 < right.start + window:
        rights[""] = (pos2 - right.start) // SEEN_BIN
    if junction.right_far_mates and pos2 >= right.end - window:
        rights["right"] = (right.end - 1 - pos2) // SEEN_BIN
    for left_flip, p in lefts.items():
        for right_flip, q in rights.items():
            if left_flip and right_flip:
                counts = junction.flipped_across["both"]
            elif left_flip or right_flip:
                counts = junction.flipped_across[left_flip or right_flip]
            else:
                counts = junction.across
            counts[(p, q)] = counts.get((p, q), 0) + 1


def seen_bins(mates: list[int], length: int, per_base: float) -> list[float]:
    """Whether the pairs of each bin of a side ``length`` bases long count (1)
    or not (0): its mates, over those the genome's mean gives it, within
    ``SEEN_COVERAGE``."""
    low, high = SEEN_COVERAGE
    seen = []
    for index, count in enumerate(mates):
        expected = min(SEEN_BIN, length - index * SEEN_BIN) * per_base
        seen.append(1.0 if expected > 0 and low <= count / expected <= high else 0.0)
    return seen


class Expectation:
    """The pairs the decay expects across joins, each pair of positions weighed
    by its two bins' weights (``seen_bins``): the decay, by distance up to
    ``longest``, and its sums over pairs of bins, kept from one join to the next."""

    def __init__(self, decay: Decay, longest: int) -> None:
        self.probability = [0.0] + [decay.probability(s) for s in range(1, longest + 1)]
        self.blocks: dict[tuple[int, int, int], float] = {}

    def block(self, first: int, left_span: int, right_span: int) -> float:
        """The decay summed over the pairs of positions of two bins: ``first``
        the distance of their nearest pair, each bin ``span`` positions past its
        first."""
        key = (first, left_span, right_span)
        if key not in self.blocks:
            probability = self.probability
            self.blocks[key] = sum(
                probability[first + t]
                * (min(t, left_span, right_span, left_span + right_span - t) + 1)
                for t in range(left_span + right_span + 1)
            )
        return self.blocks[key]

    def across(
        self,
        left: int,
        right: int,
        left_weights: list[float],
        right_weights: list[float],
    ) -> float:
        """The pairs expected across a join, ``left`` and ``right`` bases of
        window on each side, their bins' weights nearest the join first."""
        expected = 0.0
        for p, left_weight in enumerate(left_weights):
            if not left_weight:
                continue
            a0, a1 = p * SEEN_BIN + 1, min((p + 1) * SEEN_BIN, left)
            for q, right_weight in enumerate(right_weights):
                if not right_weight:
                    continue
                c0, c1 = q * SEEN_BIN + 1, min((q + 1) * SEEN_BIN, right)
                # Positions a and c from the join, one on each side, lie
                # a + c - 1 apart.
                expected += (
                    left_weight
                    * right_weight
                    * self.block(a0 + c0 - 1, a1 - a0, c1 - c0)
                )
        return expected


def score(
    agp: Path,
    pairs: Path,
    window: int = 20_000,
    min_ratio: float = 0.2,
    min_expected: float = 10.0,
    on_contigs: bool = False,
    telomeres: dict[str, tuple[int, int, int]] | None = None,
    centromeres: list[Centromere] | None = None,
) -> list[Junction]:
    """Each join of the AGP, its pairs across, those expected, and its verdict
    (its contigs' other orientations tried too); with ``on_contigs``, the
    pairs on the AGP's contigs; with ``telomeres`` (each contig's length and
    its telomeres', at its start and at its end), a join of two telomeres
    unsupported; with ``centromeres`` (the scaffolds'), the likeliest fusion
    between a scaffold's two centromeres unsupported."""
    layout = read_agp(agp)
    found = junctions(layout)
    decay, read, placed = read_pairs(pairs, layout, found, window, on_contigs)
    bases = 0
    for components in layout.components.values():
        for component in components:
            length = component.end - component.start
            decay.add_contig(length, length - 1)
            bases += length
    per_base = placed / bases if bases else 0.0
    expectation = Expectation(decay, 2 * window)
    for junction in found:
        left = min(window, junction.left.end - junction.left.start)
        right = min(window, junction.right.end - junction.right.start)
        left_seen = seen_bins(junction.left_mates, left, per_base)
        right_seen = seen_bins(junction.right_mates, right, per_base)
        junction.left_seen = side_seen(left_seen, left)
        junction.right_seen = side_seen(right_seen, right)
        junction.observed = sum(
            count
            for (p, q), count in junction.across.items()
            if left_seen[p] and right_seen[q]
        )
        junction.expected = expectation.across(left, right, left_seen, right_seen)
        sides = {
            "": (left, left_seen, right, right_seen),
            "left": (window, seen_bins(junction.left_far_mates, window, per_base)),
            "right": (window, seen_bins(junction.right_far_mates, window, per_base)),
        }
        for flip, counts in junction.flipped_across.items():
            left_length, left_weights = (
                sides["left"] if flip in ("left", "both") else sides[""][:2]
            )
            right_length, right_weights = (
                sides["right"] if flip in ("right", "both") else sides[""][2:]
            )
            expected = expectation.across(
                left_length, right_length, left_weights, right_weights
            )
            if expected < min_expected:
                continue
            observed = sum(
                count
                for (p, q), count in counts.items()
                if left_weights[p] and right_weights[q]
            )
            if not junction.flip or observed / expected > junction.flip_ratio:
                junction.flip, junction.flip_observed = flip, observed
                junction.flip_expected = expected
        if junction.expected < min_expected:
            # Too thin to judge as laid: its windows at the join leave too few
            # pairs (a repeat at a contig's end). Unless another orientation
            # was judged, its reversed contigs FLIP_ALONE windows long or
            # more, and fits FLIP_MARGIN times the least a join needs: a
            # contig laid the wrong way round, its far end's contacts at the
            # join.
            lengths = {
                "left": [junction.left.end - junction.left.start],
                "right": [junction.right.end - junction.right.start],
            }
            lengths["both"] = lengths["left"] + lengths["right"]
            unsupported = (
                junction.flip
                and min(lengths[junction.flip]) >= FLIP_ALONE * window
                and junction.flip_ratio >= FLIP_MARGIN * min_ratio
            )
            junction.verdict = "unsupported" if unsupported else "thin"
        elif (
            junction.ratio < min_ratio
            or junction.flip_ratio >= FLIP_MARGIN * junction.ratio
        ):
            junction.verdict = "unsupported"
        else:
            junction.verdict = "supported"
        if telomeres is not None:
            junction.left_telomere = telomere_at(junction.left, "right", telomeres)
            junction.right_telomere = telomere_at(junction.right, "left", telomeres)
            if junction.telomeres:
                junction.verdict = "unsupported"
    if centromeres is not None:
        between_centromeres(found, centromeres)
    logger.info(
        "%d pairs within scaffolds; %d joins: %d supported, %d unsupported, %d thin",
        read,
        len(found),
        sum(j.verdict == "supported" for j in found),
        sum(j.verdict == "unsupported" for j in found),
        sum(j.verdict == "thin" for j in found),
    )
    return found


#: The ratio of pairs across a join of two chromosomes to those expected
#: within one: a fusion's, which a join's pairs are weighed for.
FUSION_RATIO = 0.2


def fusion_rank(junction: Junction) -> tuple[int, float]:
    """How likely a join between two centromeres is their chromosomes'
    fusion, the likeliest least: a telomere on either side of it, two
    chromosome ends joined; then the odds of its pairs across, Poisson, for a
    fusion (``FUSION_RATIO`` of those expected) against within a chromosome
    (all of them). A judged join far short of its pairs ranks first, one
    that holds them last, and a thin one, whose few pairs tell little either
    way (none, when none was expected), between them."""
    telomere = bool(junction.left_telomere or junction.right_telomere)
    odds = junction.expected * (1 - FUSION_RATIO) + junction.observed * math.log(
        FUSION_RATIO
    )
    return (0 if telomere else 1, -odds)


def between_centromeres(found: list[Junction], centromeres: list[Centromere]) -> None:
    """Each join between a scaffold's two centromeres marked, and the one
    likeliest their chromosomes' fusion (``fusion_rank``) unsupported, unless
    one there already is."""
    dicentric = {
        c.sequence: (
            min(c.position, c.second_position),
            max(c.position, c.second_position),
        )
        for c in centromeres
        if c.verdict == "dicentric" and c.second_position is not None
    }
    between: dict[str, list[Junction]] = defaultdict(list)
    for junction in found:
        junction.centromeres = "no"
        span = dicentric.get(junction.scaffold)
        if span is not None and span[0] < junction.left.end < span[1]:
            junction.centromeres = "between"
            between[junction.scaffold].append(junction)
    for joins in between.values():
        if any(j.verdict == "unsupported" for j in joins):
            continue
        fusion = min(joins, key=fusion_rank)
        fusion.verdict = "unsupported"
        fusion.centromeres = "cut"


def telomere_at(
    component: Component, side: str, telomeres: dict[str, tuple[int, int, int]]
) -> int:
    """The telomere, in bases, at a component's end on ``side`` of it as it
    lies in its scaffold (0: none): its contig's, when the component reaches
    that end of its contig. A contig laid reversed has its start there."""
    if component.name not in telomeres:
        return 0
    length, start, end = telomeres[component.name]
    own_end = side == "right" if component.orientation != "-" else side == "left"
    if own_end:
        return end if component.contig_end >= length else 0
    return start if component.contig_start <= 0 else 0


def side_seen(weights: list[float], length: int) -> float:
    """The share of a side ``length`` bases long whose pairs count: its bins'
    weights, by their lengths."""
    if not length:
        return 0.0
    return (
        sum(
            weight * min(SEEN_BIN, length - index * SEEN_BIN)
            for index, weight in enumerate(weights)
        )
        / length
    )


def write_outputs(found: list[Junction], outdir: Path, prefix: str) -> None:
    """``<prefix>.junctions.tsv``, a row per join, and its MultiQC table."""
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / f"{prefix}.junctions.tsv").open("w", encoding="ascii") as sink:
        sink.write(
            "scaffold\tposition\tleft_contig\tright_contig\tobserved\texpected\tratio"
            "\tverdict\tleft_seen\tright_seen\tflip\tflip_ratio"
            "\tleft_telomere\tright_telomere\tcentromeres\n"
        )
        for j in found:
            ratio = "NA" if math.isnan(j.ratio) else f"{j.ratio:.3f}"
            flip_ratio = "NA" if math.isnan(j.flip_ratio) else f"{j.flip_ratio:.3f}"
            left_telomere = "NA" if j.left_telomere is None else j.left_telomere
            right_telomere = "NA" if j.right_telomere is None else j.right_telomere
            sink.write(
                f"{j.scaffold}\t{j.left.end}\t{j.left.name}\t{j.right.name}\t"
                f"{j.observed}\t{j.expected:.1f}\t{ratio}\t{j.verdict}\t"
                f"{j.left_seen:.2f}\t{j.right_seen:.2f}\t{j.flip or 'NA'}\t{flip_ratio}\t"
                f"{left_telomere}\t{right_telomere}\t{j.centromeres or 'NA'}\n"
            )
    counts = {
        verdict: sum(j.verdict == verdict for j in found)
        for verdict in ("supported", "unsupported", "thin")
    }
    with (outdir / f"{prefix}.junctions_mqc.tsv").open("w", encoding="ascii") as sink:
        sink.write(
            "# id: plexembler_junctions\n"
            "# section_name: Scaffold joins\n"
            "# description: each join of the genome's scaffolds, scored by the Hi-C pairs "
            "across it against the species' contact decay (plexembler junctions)\n"
            "# plot_type: table\n"
            "Sample\tJoins\tSupported\tUnsupported\tThin\n"
            f"{prefix}\t{len(found)}\t{counts['supported']}\t"
            f"{counts['unsupported']}\t{counts['thin']}\n"
        )
