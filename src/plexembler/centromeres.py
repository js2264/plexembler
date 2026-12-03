"""Each chromosome's centromere, from the Hi-C contacts between chromosomes.

In a yeast's nucleus the centromeres cluster at the spindle pole body and the
chromosome arms trail away from it (the Rabl configuration): a chromosome's
centromere contacts the other chromosomes' centromeres more than the rest of
it does, and the contacts between two chromosomes peak where their
centromeres lie (Duan et al. 2010; Marie-Nelly et al. 2014; centurion,
Varoquaux et al. 2015). ``plexembler centromeres`` finds, on each sequence it
searches (the genome's chromosomes, or a scaffolder's scaffolds), the position
whose contacts with the others' centromeres are the most enriched
(docs/plan.md, M6):

- **The contacts between sequences**, counted in bins (``--resolution``, or
  coarser, so that the search holds ``MAX_BINS`` bins at most), each count
  over the one the two bins' own pairs between sequences expect (observed over
  expected), smoothed over the 3 x 3 bins around it. A bin with fewer pairs
  than ``MIN_COVERAGE`` of the median bin's is left out (a repeat, a gap).
- **The candidates**: every bin but those within ``END_BASES``, or
  ``END_SHARE`` of its sequence, of an end. The telomeres cluster too, and
  draw the search: on a map of *S. pombe* (Mizuguchi et al. 2014), chrI's and
  chrII's centromeres came out at their ends, and 16 to 20 kb from their
  centromeres once the ends were left out.
- **The search**: each sequence's centromere first where its contacts with
  the other sequences peak highest (the median, over them, of its best bin
  with each), then, until none moves, where its contacts with the bins around
  the others' centromeres are the highest.
- **Its support**: ``agree``, the share of the other sequences whose own
  contacts with it peak within ``AGREE_BINS`` bins of their centromere;
  ``enrichment``, the geometric mean, over the other centromeres, of its
  contacts with each over their median along its sequence (one strong pair
  of centromeres alone counts for its root, the alignment of all for the
  whole); its interval, the bins
  around the peak at ``INTERVAL`` of its height above the median or more,
  across ``MAX_GAP`` bases at most of bins left out, and the bins left out
  next to it. A regional centromere's repeats are a hole in the map, its
  contacts on either side of it: on *S. pombe*'s map, each centromere's
  interval holds the hole.
- **The map shuffled**: the search finds a cross of peaks in noise too, and
  agrees with itself there, the more readily the fewer the sequences (on
  simulated maps of two to four chromosomes without a Rabl configuration,
  ``agree`` reached 1). So the same search runs on ``SHUFFLES`` copies of the
  map, the rows and the columns of each block between two sequences in their
  own random order, which keeps each block's contacts and scatters both the
  cross and each peak; the centromeres' mean enrichment must beat every
  copy's by ``MARGIN``.
- **The resolution**: the finest of ``FACTORS`` at which the mean ``agree``
  reaches ``MIN_AGREE`` and the enrichment beats the shuffles'; when none
  does, no centromere is found, as without a Rabl configuration. A
  centromere whose ``agree`` is below ``MIN_AGREE`` is ``uncertain``.
- **A second centromere**: the highest peak ``SECOND_AWAY`` or more beyond
  the first's interval, above the median, over the first's height above it
  (``second_peak``): beyond a regional centromere's broad domain, whose
  flanks peak 50 to 100 kb away on *S. pombe*'s map, and within the two arms
  that separate two fused chromosomes' centromeres. On a
  map of *S. cerevisiae*'s asynchronous cells (Lazar-Stefanita et al. 2017),
  200,000 of its pairs, in bins of 10 kb, each normal chromosome's second
  peak reached 0.18 of its first at most (*S. pombe*'s, 0.42 with 300,000
  pairs), and each of 12 fusions of two of its chromosomes end to end, 0.79
  or more: a sequence whose second peak reaches ``DICENTRIC`` holds two
  centromeres, two chromosomes joined (``dicentric``), and ``plexembler
  junctions --centromeres`` cuts the join between them likeliest their
  fusion.

The pairs are 4DN pairs (pairtools'), on the genome; or, with ``--agp``, on
the contigs a scaffolder laid out, each mate placed on its scaffold through
the AGP, as ``plexembler junctions --contigs`` places them. The outputs:
``<prefix>.centromeres.tsv``, a row per sequence searched, and
``<prefix>.centromeres.bed``, its centromeres (``uncertain`` ones left out),
a track of the browser's.
"""

from __future__ import annotations

import logging
import math
import random
import statistics
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from .junctions import Lift, open_text, read_agp

logger = logging.getLogger(__name__)

#: The resolutions tried, as multiples of ``--resolution``, finest first.
FACTORS = (1, 2, 5)
#: The most bins the search holds; a larger genome is binned coarser.
MAX_BINS = 1_500
#: A bin with fewer pairs than this share of the median bin's is left out.
MIN_COVERAGE = 0.2
#: The search leaves out the bins within this many bases of an end, or within
#: this share of the sequence, whichever is more.
END_BASES = 30_000
END_SHARE = 0.05
#: The bins on each side of another sequence's centromere its contacts are
#: counted in.
WINDOW = 1
#: How near its centromere, in bins, another sequence's own peak agrees.
AGREE_BINS = 2
#: The mean ``agree`` at which a resolution's centromeres are kept, and below
#: which a centromere is ``uncertain``.
MIN_AGREE = 0.5
#: How far beyond the first's interval, at least, the second peak is sought,
#: in bases.
SECOND_AWAY = 100_000
#: The bins left out (too few pairs) a centromere's interval reaches across,
#: in bases: a regional centromere's repeats, which no mate maps in.
MAX_GAP = 100_000
#: The second peak's height over the first's, both above the median, from
#: which a sequence holds two centromeres.
DICENTRIC = 0.6
#: A centromere's interval: its bins at this share of the peak's height above
#: the median, or more.
INTERVAL = 0.5
#: Rounds of the search, at most.
ROUNDS = 20
#: Added to a contact and to its median before their ratio is taken, the
#: contacts' expected value being 1: an empty window counts as little.
PSEUDO = 0.1
#: The searches of the map shuffled that its centromeres must beat (one
#: chance in forty that noise does, at each resolution tried), and their
#: random generator's seed.
SHUFFLES = 39
SEED = 1
#: How far above the shuffles' best the centromeres' enrichment must be: on
#: simulated maps without a Rabl configuration, the few the shuffles let pass
#: beat them by 1 % at most; real maps' centromeres, by 70 % or more.
MARGIN = 1.1


@dataclass
class Centromere:
    """A sequence's centromere: its interval, 0-based and half-open, its peak,
    and their support."""

    sequence: str
    length: int
    start: int
    end: int
    position: int
    resolution: int
    agree: float
    enrichment: float
    second_peak: float
    second_position: int | None
    #: The verdict a table gives, read back as written (its numbers rounded).
    called: str | None = None

    @property
    def verdict(self) -> str:
        if self.called is not None:
            return self.called
        if self.agree < MIN_AGREE:
            return "uncertain"
        return "dicentric" if self.second_peak >= DICENTRIC else "centromere"


@dataclass
class Search:
    """What the search found at one resolution, and the highest mean
    enrichment its shuffles found."""

    resolution: int
    centromeres: list[Centromere]
    null: float = 0.0

    @property
    def agree(self) -> float:
        if not self.centromeres:
            return 0.0
        return statistics.fmean(c.agree for c in self.centromeres)

    @property
    def enrichment(self) -> float:
        return enrichment(self.centromeres)

    @property
    def kept(self) -> bool:
        """Its centromeres agree, and their contacts beat every shuffle's."""
        return (
            bool(self.centromeres)
            and self.agree >= MIN_AGREE
            and self.enrichment > MARGIN * self.null
        )


class Bins:
    """The sequences searched, cut into bins of one size, one index for all."""

    def __init__(self, lengths: dict[str, int], size: int) -> None:
        self.size = size
        self.lengths = lengths
        self.offset: dict[str, int] = {}
        self.blocks: list[tuple[str, int, int]] = []
        total = 0
        for name, length in lengths.items():
            count = -(-length // size)
            self.offset[name] = total
            self.blocks.append((name, total, total + count))
            total += count
        self.count = total

    def of(self, name: str, position: int) -> int | None:
        """The bin of a position, or None off the sequences searched."""
        offset = self.offset.get(name)
        if offset is None or not 0 <= position < self.lengths[name]:
            return None
        return offset + position // self.size


@dataclass
class Contacts:
    """The pairs between sequences, by pair of bins (the lower index first),
    and each bin's mates, at the finest resolution."""

    bins: Bins
    between: Counter[tuple[int, int]]
    coverage: list[int]
    pairs: int

    def coarser(self, factor: int) -> Contacts:
        """The same contacts in bins ``factor`` times as large."""
        if factor == 1:
            return self
        bins = Bins(self.bins.lengths, self.bins.size * factor)
        index = [0] * self.bins.count
        for (_name, first, last), (_, offset, _) in zip(
            self.bins.blocks, bins.blocks, strict=True
        ):
            for fine in range(first, last):
                index[fine] = offset + (fine - first) // factor
        coverage = [0] * bins.count
        for fine, mates in enumerate(self.coverage):
            coverage[index[fine]] += mates
        between: Counter[tuple[int, int]] = Counter()
        for (one, two), count in self.between.items():
            between[(index[one], index[two])] += count
        return Contacts(bins, between, coverage, self.pairs)


def read_lengths(pairs: Path) -> dict[str, int]:
    """The sequences' lengths, from the pairs' ``#chromsize`` lines."""
    lengths: dict[str, int] = {}
    with open_text(pairs) as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            if line.startswith("#chromsize:"):
                fields = line.split()
                lengths[fields[1]] = int(fields[2])
    return lengths


def agp_lengths(agp: Path) -> dict[str, int]:
    """Each scaffold's length, from its AGP."""
    lengths: dict[str, int] = {}
    with open_text(agp) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"{agp}: an AGP line of {len(fields)} columns")
            lengths[fields[0]] = max(lengths.get(fields[0], 0), int(fields[2]))
    return lengths


def read_chromosomes(names: Path) -> set[str]:
    """The chromosomes of ``plexembler finalize``'s table of names."""
    with names.open(encoding="ascii") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if "name" not in header or "role" not in header:
            raise ValueError(f"{names}: no columns name and role")
        name, role = header.index("name"), header.index("role")
        return {
            cells[name]
            for cells in (line.rstrip("\n").split("\t") for line in handle)
            if len(cells) > max(name, role) and cells[role] == "chromosome"
        }


def bin_size(lengths: dict[str, int], resolution: int) -> int:
    """``resolution``, or coarser, so that the sequences hold ``MAX_BINS``
    bins at most: a multiple of 1 kb."""
    total = sum(lengths.values())
    needed = math.ceil(total / MAX_BINS / 1_000) * 1_000
    return max(resolution, needed)


def read_contacts(
    pairs: Path, lengths: dict[str, int], size: int, agp: Path | None = None
) -> Contacts:
    """The pairs on the sequences searched: each mate counted in its bin, the
    pairs between two sequences by pair of bins. With ``agp``, the pairs are on
    its contigs, each mate placed on its scaffold first."""
    lift = Lift(read_agp(agp)) if agp is not None else None
    bins = Bins(lengths, size)
    coverage = [0] * bins.count
    between: Counter[tuple[int, int]] = Counter()
    pairs_read = 0
    with open_text(pairs) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 6)
            if len(fields) < 5:
                continue
            chrom1, chrom2 = fields[1], fields[3]
            pos1, pos2 = int(fields[2]) - 1, int(fields[4]) - 1
            if lift is not None:
                one, two = lift(chrom1, pos1), lift(chrom2, pos2)
                if one is None or two is None:
                    continue
                (chrom1, pos1), (chrom2, pos2) = one, two
            first, second = bins.of(chrom1, pos1), bins.of(chrom2, pos2)
            if first is None or second is None:
                continue
            pairs_read += 1
            coverage[first] += 1
            coverage[second] += 1
            if chrom1 != chrom2:
                key = (first, second) if first < second else (second, first)
                between[key] += 1
    return Contacts(bins, between, coverage, pairs_read)


def smooth_rows(matrix: list[list[float]], blocks: list[tuple[int, int]]) -> None:
    """Each row's values, summed with their neighbours' within each block, in
    place."""
    for row in matrix:
        for first, last in blocks:
            segment = row[first:last]
            if len(segment) < 2:
                continue
            left = [0.0, *segment[:-1]]
            right = [*segment[1:], 0.0]
            row[first:last] = [
                a + b + c for a, b, c in zip(left, segment, right, strict=True)
            ]


def observed_over_expected(contacts: Contacts, usable: list[bool]) -> list[list[float]]:
    """The contacts between sequences, each over the count its two bins' mates
    expect (their coverage, within and between sequences, which a bin's
    biases set: its sites, its mappability), as a share of all the contacts
    between sequences. Not over the two bins' own contacts between sequences:
    a centromere's are mostly with the other centromeres, and would cancel
    them."""
    count = contacts.bins.count
    coverage = [float(m) if usable[b] else 0.0 for b, m in enumerate(contacts.coverage)]
    total = sum(coverage)
    # The pairs of bins on two sequences: their coverages' products, summed.
    same = sum(
        sum(coverage[first:last]) ** 2 for _, first, last in contacts.bins.blocks
    )
    between_pairs = sum(
        pairs
        for (one, two), pairs in contacts.between.items()
        if usable[one] and usable[two]
    )
    matrix = [[0.0] * count for _ in range(count)]
    if not between_pairs:
        return matrix
    scale = (total**2 - same) / 2 / between_pairs
    for (one, two), pairs in contacts.between.items():
        if usable[one] and usable[two]:
            value = pairs * scale / (coverage[one] * coverage[two])
            matrix[one][two] = value
            matrix[two][one] = value
    return matrix


def smoothed(matrix: list[list[float]], bins: Bins) -> list[list[float]]:
    """The matrix, each value the mean of the 3 x 3 around it, within its two
    sequences."""
    blocks = [(first, last) for _, first, last in bins.blocks]
    copy = [list(row) for row in matrix]
    smooth_rows(copy, blocks)
    # The matrix is symmetric: its columns smoothed are its rows', transposed.
    copy = [list(column) for column in zip(*copy, strict=True)]
    smooth_rows(copy, blocks)
    return [[value / 9 for value in row] for row in copy]


def shuffled(
    matrix: list[list[float]], bins: Bins, usable: list[bool], rng: random.Random
) -> list[list[float]]:
    """The matrix, the rows and the columns of each block between two
    sequences in their own random order, among the bins kept (those left out
    stay empty, where they are): each block's contacts as they were, but
    neither at one place for all of a sequence's blocks nor together around a
    peak."""
    copy = [[0.0] * bins.count for _ in range(bins.count)]
    kept = [
        [b for b in range(first, last) if usable[b]] for _, first, last in bins.blocks
    ]
    for index, rows in enumerate(kept):
        for columns in kept[index + 1 :]:
            if not rows or not columns:
                continue
            row_order = rng.sample(rows, len(rows))
            column_order = rng.sample(columns, len(columns))
            for row, origin_row in zip(rows, row_order, strict=True):
                source = matrix[origin_row]
                target = copy[row]
                for column, origin in zip(columns, column_order, strict=True):
                    value = source[origin]
                    target[column] = value
                    copy[column][row] = value
    return copy


def locate(
    matrix: list[list[float]], bins: Bins, usable: list[bool]
) -> list[Centromere]:
    """Each sequence's centromere in a smoothed matrix of observed over
    expected."""
    size = bins.size
    candidates: dict[str, list[int]] = {}
    for name, first, last in bins.blocks:
        margin = max(math.ceil(END_BASES / size), int(END_SHARE * (last - first)))
        kept = [b for b in range(first + margin, last - margin) if usable[b]]
        if kept:
            candidates[name] = kept
    names = list(candidates)
    if len(names) < 2:
        return []
    block = {name: (first, last) for name, first, last in bins.blocks}

    def median_best(row: list[float], name: str) -> float:
        return statistics.median(
            max(row[block[other][0] : block[other][1]])
            for other in names
            if other != name
        )

    centre = {
        name: max(candidates[name], key=lambda b, n=name: median_best(matrix[b], n))
        for name in names
    }

    def profile(name: str, around: dict[str, int]) -> dict[int, float]:
        windows = []
        for other in names:
            if other == name:
                continue
            first, last = block[other]
            low = max(first, around[other] - WINDOW)
            windows.append((low, min(last, around[other] + WINDOW + 1)))
        return {
            b: statistics.fmean(
                statistics.fmean(matrix[b][low:high]) for low, high in windows
            )
            for b in candidates[name]
        }

    profiles: dict[str, dict[int, float]] = {}
    for _ in range(ROUNDS):
        profiles = {name: profile(name, centre) for name in names}
        moved = {
            name: max(values, key=values.__getitem__)
            for name, values in profiles.items()
        }
        if moved == centre:
            break
        centre = moved
    return [
        _centromere(name, centre, profiles[name], matrix, candidates, bins, usable)
        for name in names
    ]


def enrichment(found: list[Centromere]) -> float:
    """The centromeres' mean enrichment, the statistic their shuffles are
    held to."""
    return statistics.fmean(c.enrichment for c in found) if found else 0.0


def search(contacts: Contacts, shuffles: int = SHUFFLES) -> Search:
    """Each sequence's centromere, at the contacts' resolution; and the
    highest mean enrichment of ``shuffles`` searches of the map shuffled,
    which the centromeres' must beat (a search finds a cross of peaks in
    noise too, the more readily the fewer the sequences)."""
    bins = contacts.bins
    mates = [m for m in contacts.coverage if m > 0]
    floor = MIN_COVERAGE * statistics.median(mates) if mates else math.inf
    usable = [m >= floor for m in contacts.coverage]
    ratios = observed_over_expected(contacts, usable)
    found = locate(smoothed(ratios, bins), bins, usable)
    observed = enrichment(found)
    rng = random.Random(SEED)
    null = 0.0
    for _ in range(shuffles if found else 0):
        null = max(
            null,
            enrichment(
                locate(
                    smoothed(shuffled(ratios, bins, usable, rng), bins), bins, usable
                )
            ),
        )
        if MARGIN * null >= observed:
            break
    return Search(bins.size, found, null)


def _centromere(
    name: str,
    centre: dict[str, int],
    values: dict[int, float],
    matrix: list[list[float]],
    candidates: dict[str, list[int]],
    bins: Bins,
    usable: list[bool],
) -> Centromere:
    size = bins.size
    first = bins.offset[name]
    length = bins.lengths[name]
    last = first + -(-length // size)
    peak = centre[name]
    height = values[peak]
    median = statistics.median(values.values())
    above = height - median
    threshold = median + INTERVAL * above
    gap = MAX_GAP // size

    def reach(step: int) -> int:
        """The interval's last bin on one side: each candidate at the
        threshold or above, across ``gap`` bins left out at most."""
        edge = here = peak
        skipped = 0
        while True:
            here += step
            if here in values:
                if values[here] < threshold:
                    return edge
                edge, skipped = here, 0
            elif first <= here < last and not usable[here] and skipped < gap:
                skipped += 1
            else:
                return edge

    def hole(edge: int, step: int) -> int:
        """The interval's edge, moved across the bins left out next to it
        (``gap`` at most): a centromere's repeats, where it lies."""
        here = edge
        while (
            abs(here + step - edge) <= gap
            and first <= here + step < last
            and not usable[here + step]
        ):
            here += step
        return here

    low, high = hole(reach(-1), -1), hole(reach(1), 1)
    away = [
        b
        for b in values
        if (b < low and (low - b) * size >= SECOND_AWAY)
        or (b > high and (b - high) * size >= SECOND_AWAY)
    ]
    second = max(away, key=values.__getitem__) if away else None
    second_peak = (
        (values[second] - median) / above if second is not None and above > 0 else 0.0
    )
    agreeing = 0
    logs = []
    for other, kept in candidates.items():
        if other == name:
            continue
        row = matrix[peak]
        best = max(kept, key=row.__getitem__)
        agreeing += abs(best - centre[other]) <= AGREE_BINS
        # Its contacts with this other centromere, over their median along
        # the sequence.
        low_bin, high_bin = centre[other] - WINDOW, centre[other] + WINDOW + 1

        def contact(b: int, low: int = low_bin, high: int = high_bin) -> float:
            return statistics.fmean(matrix[b][low:high])

        baseline = statistics.median(contact(b) for b in values)
        logs.append(math.log((contact(peak) + PSEUDO) / (baseline + PSEUDO)))
    return Centromere(
        sequence=name,
        length=length,
        start=(low - first) * size,
        end=min(length, (high - first + 1) * size),
        position=min(length - 1, (peak - first) * size + size // 2),
        resolution=size,
        agree=agreeing / (len(candidates) - 1),
        enrichment=math.exp(statistics.fmean(logs)),
        second_peak=second_peak,
        second_position=(
            min(length - 1, (second - first) * size + size // 2)
            if second is not None
            else None
        ),
    )


def find(
    pairs: Path,
    resolution: int,
    agp: Path | None = None,
    chromosomes: Iterable[str] | None = None,
    min_length: int = 100_000,
    sizes: dict[str, int] | None = None,
) -> tuple[Search | None, list[Search]]:
    """The centromeres of the sequences searched, at the finest resolution
    whose centromeres agree, and every resolution's search.

    The sequences searched: ``chromosomes`` when given, else each sequence of
    ``min_length`` bases or more; their lengths from ``sizes``, the AGP's
    scaffolds, or the pairs' ``#chromsize`` lines.
    """
    if sizes is None:
        sizes = agp_lengths(agp) if agp is not None else read_lengths(pairs)
    if not sizes:
        raise ValueError(f"{pairs}: no #chromsize lines; give the sequences' sizes")
    if chromosomes is not None:
        wanted = set(chromosomes)
        lengths = {n: v for n, v in sizes.items() if n in wanted}
    else:
        lengths = {n: v for n, v in sizes.items() if v >= min_length}
    tried: list[Search] = []
    if len(lengths) < 2:
        return None, tried
    size = bin_size(lengths, resolution)
    contacts = read_contacts(pairs, lengths, size, agp)
    logger.info(
        "%d pairs on %d sequences, %d between two of them",
        contacts.pairs,
        len(lengths),
        sum(contacts.between.values()),
    )
    for factor in FACTORS:
        found = search(contacts.coarser(factor))
        tried.append(found)
        logger.info(
            "At %d kb: the centromeres' mean agreement %.2f, their mean enrichment "
            "%.2f, %.2f at most in %d shuffles of the map",
            found.resolution // 1_000,
            found.agree,
            found.enrichment,
            found.null,
            SHUFFLES,
        )
        if found.kept:
            return found, tried
    return None, tried


def write_outputs(
    kept: Search | None,
    outdir: Path,
    prefix: str,
    tried: list[Search] | None = None,
) -> None:
    """The table of centromeres and their BED. When none was found, each
    sequence searched (``tried``'s) is a row of its own, its verdict ``none``."""
    outdir.mkdir(parents=True, exist_ok=True)
    found = kept.centromeres if kept is not None else []
    with (outdir / f"{prefix}.centromeres.tsv").open("w", encoding="ascii") as sink:
        sink.write(
            "sequence\tlength_bp\tstart\tend\tposition\tresolution_bp\tagree\t"
            "enrichment\tsecond_peak\tsecond_position\tverdict\n"
        )
        if kept is None and tried:
            for c in tried[0].centromeres:
                sink.write(f"{c.sequence}\t{c.length}\t" + "NA\t" * 8 + "none\n")
        for c in found:
            sink.write(
                f"{c.sequence}\t{c.length}\t{c.start}\t{c.end}\t{c.position}\t"
                f"{c.resolution}\t{c.agree:.2f}\t{c.enrichment:.2f}\t"
                f"{c.second_peak:.2f}\t"
                f"{'' if c.second_position is None else c.second_position}\t"
                f"{c.verdict}\n"
            )
    with (outdir / f"{prefix}.centromeres.bed").open("w", encoding="ascii") as sink:
        for c in found:
            if c.verdict == "uncertain":
                continue
            score = round(1000 * c.agree)
            sink.write(f"{c.sequence}\t{c.start}\t{c.end}\tcentromere\t{score}\t.\n")
            if c.verdict == "dicentric" and c.second_position is not None:
                start = max(0, c.second_position - c.resolution // 2)
                end = min(c.length, start + c.resolution)
                sink.write(
                    f"{c.sequence}\t{start}\t{end}\tcentromere_second\t{score}\t.\n"
                )


def read_table(path: Path) -> list[Centromere]:
    """``<prefix>.centromeres.tsv``, as written, each verdict as it says: the
    sequences where none was found left out."""
    found = []
    with path.open(encoding="ascii") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        column = {name: index for index, name in enumerate(header)}
        for wanted in ("sequence", "position", "second_position", "verdict"):
            if wanted not in column:
                raise ValueError(f"{path}: no column {wanted}")
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            if cells[column["verdict"]] == "none":
                continue
            second = cells[column["second_position"]]
            found.append(
                Centromere(
                    sequence=cells[column["sequence"]],
                    length=int(cells[column["length_bp"]]),
                    start=int(cells[column["start"]]),
                    end=int(cells[column["end"]]),
                    position=int(cells[column["position"]]),
                    resolution=int(cells[column["resolution_bp"]]),
                    agree=float(cells[column["agree"]]),
                    enrichment=float(cells[column["enrichment"]]),
                    second_peak=float(cells[column["second_peak"]]),
                    second_position=int(second) if second else None,
                    called=cells[column["verdict"]],
                )
            )
    return found
