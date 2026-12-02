"""A species' ploidy, heterozygosity and aneuploidy, from its reads on its genome.

``plexembler ploidy`` weighs three kinds of evidence (docs/plan.md, M6):

- **Depth** (``--depth SOURCE=FILE``, a library's each): mosdepth's mean depth
  in windows of the genome (``mosdepth --by``, its ``regions.bed.gz``). A
  sequence's depth is the median of its windows'; its copies, the species'
  ploidy times its depth over the median of every chromosome's windows. A
  chromosome measured on ``MIN_WINDOWS`` windows or more, whose copies round
  to another number than the ploidy, is aneuploid: a ``gain`` or a ``loss``
  when every library says so, ``uncertain`` when they disagree. An
  organelle's copies are counted per cell, as a chromosome's.
- **Allele balance** (``--vcf SOURCE=FILE``, a caller's each): each
  heterozygous site's second allele's share of its reads (its ``AD``, summed
  over the VCF's samples), from Clair3 on the nanopore reads and bcftools on
  the WGS reads, on the chromosomes. A site is heterozygous when it has
  ``MIN_DEPTH`` reads or more, its second allele ``MIN_MINOR`` or more and
  ``MIN_SHARE`` of them; a site deeper than ``MAX_DEPTH`` times the median
  one's is a collapsed repeat, left out. The balance tells the ploidy, as
  nQuire weighs it (Weiß et al. 2018): around 1/2 for a diploid, 1/3 for a
  triploid, 1/4 and 1/2 for a tetraploid. The sites' reads are fitted, for
  each ploidy of ``PLOIDIES``, by a mixture of binomials at its fractions and a
  uniform share of noise (EM, the fractions fixed); the ploidy of the smallest
  BIC wins. Fewer sites than ``MIN_SITES``, or fewer than
  ``MIN_HETEROZYGOSITY`` per kb of the chromosomes, says ``1``: haploid, or
  homozygous, which the balance cannot tell apart.
- **Smudgeplot** (``--smudgeplot``): its report's smudge holding the most
  k-mer pairs of the WGS reads: ``AB`` a diploid's, ``AAB`` a triploid's,
  ``AAAB`` and ``AABB`` a tetraploid's.

The copies are counted with the samplesheet's ploidy (``--ploidy``), or else
the balance's, or else 1. Writes:

- ``<prefix>.ploidy.tsv``: a row per chromosome and organelle: its depth and
  copies by library, its heterozygous sites, per kb, and their median balance
  by caller, and its aneuploidy;
- ``<prefix>.allele_balance.tsv``: the heterozygous sites, by caller, in bins
  of ``BIN`` of their balance;
- ``<prefix>.ploidy.json``: each verdict and its evidence;
- ``<prefix>.ploidy_mqc.tsv``: its row of MultiQC's general statistics.
"""

from __future__ import annotations

import json
import logging
import math
import re
import statistics
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from .junctions import open_text

logger = logging.getLogger(__name__)

#: The ploidies the allele balance is fitted for (1 is told by its absence).
PLOIDIES = (2, 3, 4)
#: The reads a heterozygous site needs: all its two alleles', and its second's.
MIN_DEPTH = 10
MIN_MINOR = 3
#: The second allele's least share of a site's reads: below, an error.
MIN_SHARE = 0.1
#: A site deeper than this many times the median site's: a collapsed repeat.
MAX_DEPTH = 2.5
#: The heterozygous sites a balance is fitted on, at least, and per kb of the
#: chromosomes: fewer says haploid, or homozygous.
MIN_SITES = 50
MIN_HETEROZYGOSITY = 0.1
#: The windows a chromosome's copies are judged on, at least.
MIN_WINDOWS = 5
#: The histogram of the balance: its bins' width.
BIN = 0.02
#: The EM's rounds, at most, and the gain in log-likelihood it stops below.
ROUNDS = 1_000
TOLERANCE = 1e-6
#: A smudge's name: ``AAB`` (letters), or ``4A1B`` (counts).
SMUDGE = re.compile(r"(?:(?P<a>\d+)A(?P<b>\d+)B|(?P<letters>A+B+))")


@dataclass(frozen=True)
class Sequence:
    """A sequence of the genome: its name, role and length."""

    name: str
    role: str
    length: int


@dataclass(frozen=True)
class Site:
    """A variant site: its two main alleles' reads, and its second's."""

    sequence: str
    position: int
    depth: int
    minor: int

    @property
    def balance(self) -> float:
        return self.minor / self.depth


@dataclass
class Copies:
    """A library's depth on each sequence, and the copies it says."""

    source: str
    median: float
    depth: dict[str, float]
    windows: dict[str, int]
    copies: dict[str, float]


@dataclass(frozen=True)
class Fit:
    """A ploidy's mixture fitted to the sites: its log-likelihood, its BIC and
    the noise's share."""

    ploidy: int
    log_likelihood: float
    bic: float
    noise: float


@dataclass
class Balance:
    """A caller's heterozygous sites on the chromosomes, and their ploidy."""

    source: str
    sites: list[Site]
    per_kb: float
    fits: list[Fit] = field(default_factory=list)
    ploidy: int = 1


@dataclass(frozen=True)
class Smudge:
    """Smudgeplot's smudge holding the most k-mer pairs."""

    name: str
    ploidy: int
    share: float


@dataclass
class Ploidy:
    """Every verdict on a species' ploidy, and their evidence."""

    species: str
    declared: int | None
    ploidy: int
    sequences: list[Sequence]
    copies: list[Copies]
    balances: list[Balance]
    smudge: Smudge | None

    def aneuploidy(self, name: str) -> str:
        """A chromosome's: ``gain``, ``loss``, ``none``, ``uncertain`` when its
        libraries disagree, or ``NA`` when none measures it on enough windows."""
        calls = set()
        for copies in self.copies:
            if copies.windows.get(name, 0) < MIN_WINDOWS:
                continue
            rounded = math.floor(copies.copies[name] + 0.5)
            calls.add(
                "gain"
                if rounded > self.ploidy
                else "loss"
                if rounded < self.ploidy
                else "none"
            )
        if not calls:
            return "NA"
        return calls.pop() if len(calls) == 1 else "uncertain"

    @property
    def aneuploid(self) -> list[Sequence]:
        """The chromosomes gained or lost."""
        return [
            s
            for s in self.sequences
            if s.role == "chromosome" and self.aneuploidy(s.name) in ("gain", "loss")
        ]


def read_sequences(path: Path) -> list[Sequence]:
    """``plexembler finalize``'s table of names: each sequence's name, role and
    length."""
    with open_text(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        missing = sorted({"name", "role", "length_bp"} - set(header))
        if missing:
            raise ValueError(f"{path}: no column {', '.join(missing)}")
        name, role, length = (
            header.index(column) for column in ("name", "role", "length_bp")
        )
        sequences = []
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            if len(cells) > max(name, role, length):
                sequences.append(Sequence(cells[name], cells[role], int(cells[length])))
    if not any(s.role == "chromosome" for s in sequences):
        raise ValueError(f"{path}: no chromosome")
    return sequences


def read_windows(path: Path) -> dict[str, list[float]]:
    """mosdepth's windows (``regions.bed.gz``): each sequence's windows' mean
    depths, in their order."""
    windows: dict[str, list[float]] = {}
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            cells = line.rstrip("\n").split("\t")
            try:
                depth = float(cells[-1])
            except ValueError:
                depth = None
            if len(cells) < 4 or depth is None:
                raise ValueError(f"{path}, line {number}: not mosdepth's windows")
            windows.setdefault(cells[0], []).append(depth)
    return windows


def count_copies(
    source: str,
    windows: dict[str, list[float]],
    sequences: list[Sequence],
    ploidy: int,
) -> Copies:
    """A library's depth on each sequence, the median of its windows', and its
    copies: the ploidy times its depth over the chromosomes' windows' median."""
    pooled = [
        depth
        for sequence in sequences
        if sequence.role == "chromosome"
        for depth in windows.get(sequence.name, [])
    ]
    if not pooled:
        raise ValueError(f"{source}: no window on the chromosomes")
    median = statistics.median(pooled)
    if median <= 0:
        raise ValueError(f"{source}: the chromosomes' median depth is 0")
    depth = {
        s.name: statistics.median(windows[s.name])
        for s in sequences
        if windows.get(s.name)
    }
    return Copies(
        source,
        median,
        depth,
        {name: len(windows[name]) for name in depth},
        {name: ploidy * value / median for name, value in depth.items()},
    )


def read_sites(path: Path) -> list[Site]:
    """A VCF's single-base variants that passed its filters, each with its two
    main alleles' reads and its second's (``AD``, summed over its samples)."""
    sites = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            cells = line.rstrip("\n").split("\t")
            if len(cells) < 10 or cells[6] not in ("PASS", "."):
                continue
            alleles = [cells[3], *cells[4].split(",")]
            if any(len(a) != 1 for a in alleles if a not in ("*", "<*>", "<NON_REF>")):
                continue
            keys = cells[8].split(":")
            if "AD" not in keys:
                continue
            at = keys.index("AD")
            reads = [0] * len(alleles)
            for sample in cells[9:]:
                values = sample.split(":")
                if len(values) <= at:
                    continue
                for index, value in enumerate(values[at].split(",")):
                    if index < len(reads) and value.isdigit():
                        reads[index] += int(value)
            first, second = sorted(reads, reverse=True)[:2]
            sites.append(Site(cells[0], int(cells[1]), first + second, second))
    return sites


def lowest(depth: int) -> int:
    """The fewest reads a site's second allele needs, at this depth."""
    return max(MIN_MINOR, math.ceil(MIN_SHARE * depth))


def heterozygous(sites: list[Site], chromosomes: set[str]) -> list[Site]:
    """The heterozygous sites on the chromosomes, collapsed repeats left out."""
    candidates = [
        s
        for s in sites
        if s.sequence in chromosomes
        and s.depth >= MIN_DEPTH
        and s.minor >= lowest(s.depth)
    ]
    if not candidates:
        return []
    limit = MAX_DEPTH * statistics.median(s.depth for s in candidates)
    return [s for s in candidates if s.depth <= limit]


def _log_binomial(n: int, k: int, p: float) -> float:
    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + k * math.log(p)
        + (n - k) * math.log(1 - p)
    )


def folded(depth: int, fraction: float) -> list[float]:
    """The probabilities of the second allele's reads, from ``lowest(depth)``
    to ``depth // 2``, of a site whose alleles are at ``fraction`` and ``1 -
    fraction``: each binomial folded on the half, given the site was kept."""
    low = lowest(depth)
    values = []
    for minor in range(low, depth // 2 + 1):
        value = math.exp(_log_binomial(depth, minor, fraction))
        if 2 * minor != depth:
            value += math.exp(_log_binomial(depth, minor, 1 - fraction))
        values.append(value)
    total = sum(values)
    if total <= 0:
        return [1 / len(values)] * len(values)
    return [value / total for value in values]


def fit(sites: list[Site], ploidy: int) -> Fit:
    """A ploidy's mixture fitted to the sites by EM: a folded binomial at each
    of its fractions (1/p to 1/2), and a uniform share of noise, their weights
    free, the fractions fixed."""
    fractions = [k / ploidy for k in range(1, ploidy // 2 + 1)]
    counts = Counter((s.depth, s.minor) for s in sites)
    cache: dict[tuple[int, float], list[float]] = {}
    rows = []
    for (depth, minor), count in counts.items():
        low = lowest(depth)
        row = []
        for fraction in fractions:
            key = (depth, fraction)
            if key not in cache:
                cache[key] = folded(depth, fraction)
            row.append(cache[key][minor - low])
        row.append(1 / (depth // 2 - low + 1))
        rows.append((count, row))
    components = len(fractions) + 1
    weights = [1 / components] * components
    total = sum(counts.values())
    previous = -math.inf
    likelihood = -math.inf
    for _ in range(ROUNDS):
        shares = [0.0] * components
        likelihood = 0.0
        for count, row in rows:
            terms = [w * p for w, p in zip(weights, row, strict=True)]
            mixture = sum(terms)
            likelihood += count * math.log(mixture)
            for index, term in enumerate(terms):
                shares[index] += count * term / mixture
        weights = [share / total for share in shares]
        if likelihood - previous < TOLERANCE:
            break
        previous = likelihood
    bic = -2 * likelihood + (components - 1) * math.log(total)
    return Fit(ploidy, likelihood, bic, weights[-1])


def weigh(source: str, sites: list[Site], sequences: list[Sequence]) -> Balance:
    """A caller's heterozygous sites on the chromosomes, and the ploidy their
    balance says."""
    chromosomes = {s.name for s in sequences if s.role == "chromosome"}
    kept = heterozygous(sites, chromosomes)
    length = sum(s.length for s in sequences if s.role == "chromosome")
    balance = Balance(source, kept, 1_000 * len(kept) / length)
    if len(kept) >= MIN_SITES and balance.per_kb >= MIN_HETEROZYGOSITY:
        balance.fits = [fit(kept, ploidy) for ploidy in PLOIDIES]
        balance.ploidy = min(balance.fits, key=lambda f: f.bic).ploidy
    return balance


def smudge_ploidy(name: str) -> int:
    """A smudge's ploidy: its letters, or its counts (``4A1B``, 5)."""
    match = SMUDGE.fullmatch(name)
    if match is None:
        raise ValueError(f"{name!r} is not a smudge")
    if match["letters"]:
        return len(name)
    return int(match["a"]) + int(match["b"])


def read_smudgeplot(path: Path) -> Smudge | None:
    """Smudgeplot's report (``smudge_report.tsv``): its smudge holding the most
    k-mer pairs, or None when it holds none."""
    with open_text(path) as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    if len(lines) < 2:
        raise ValueError(f"{path}: not Smudgeplot's report")
    header, row = lines[0], lines[1]
    smudges = {}
    for name, value in zip(header, row, strict=False):
        if SMUDGE.fullmatch(name):
            try:
                smudges[name] = float(value)
            except ValueError:
                continue
    total = sum(smudges.values())
    if not smudges or total <= 0:
        return None
    best = max(smudges, key=lambda name: smudges[name])
    return Smudge(best, smudge_ploidy(best), smudges[best] / total)


def judge(
    species: str,
    sequences: list[Sequence],
    windows: dict[str, dict[str, list[float]]],
    sites: dict[str, list[Site]],
    smudge: Smudge | None,
    declared: int | None,
) -> Ploidy:
    """Every verdict on a species' ploidy: the balance's by caller, and the
    copies of each sequence by library, counted with the declared ploidy, or
    else the balance's."""
    balances = [weigh(source, found, sequences) for source, found in sites.items()]
    estimated = Counter(b.ploidy for b in balances).most_common(1)
    ploidy = declared or (estimated[0][0] if estimated else 1)
    copies = [
        count_copies(source, depths, sequences, ploidy)
        for source, depths in windows.items()
    ]
    return Ploidy(species, declared, ploidy, sequences, copies, balances, smudge)


def _number(value: float | None, digits: int = 2) -> str:
    return "NA" if value is None else f"{value:.{digits}f}"


def write_outputs(found: Ploidy, outdir: Path, prefix: str) -> dict[str, Path]:
    """The table of sequences, the histogram of the balance, the verdicts' JSON
    and MultiQC's row."""
    outdir.mkdir(parents=True, exist_ok=True)
    paths = {
        "table": outdir / f"{prefix}.ploidy.tsv",
        "balance": outdir / f"{prefix}.allele_balance.tsv",
        "json": outdir / f"{prefix}.ploidy.json",
        "multiqc": outdir / f"{prefix}.ploidy_mqc.tsv",
    }
    shown = [s for s in found.sequences if s.role in ("chromosome", "organelle")]
    header = ["sequence", "role", "length_bp"]
    for copies in found.copies:
        header += [f"depth_{copies.source}", f"copies_{copies.source}"]
    for balance in found.balances:
        header += [
            f"heterozygous_{balance.source}",
            f"per_kb_{balance.source}",
            f"balance_{balance.source}",
        ]
    header.append("aneuploidy")
    with paths["table"].open("w", encoding="utf-8") as sink:
        sink.write("\t".join(header) + "\n")
        for sequence in shown:
            cells = [sequence.name, sequence.role, str(sequence.length)]
            for copies in found.copies:
                cells += [
                    _number(copies.depth.get(sequence.name), 1),
                    _number(copies.copies.get(sequence.name)),
                ]
            for balance in found.balances:
                own = [s.balance for s in balance.sites if s.sequence == sequence.name]
                cells += [
                    str(len(own)),
                    _number(1_000 * len(own) / sequence.length, 3),
                    _number(statistics.median(own) if own else None, 3),
                ]
            cells.append(
                found.aneuploidy(sequence.name)
                if sequence.role == "chromosome"
                else "NA"
            )
            sink.write("\t".join(cells) + "\n")
    bins = round(0.5 / BIN)
    with paths["balance"].open("w", encoding="utf-8") as sink:
        sink.write("\t".join(["balance", *(b.source for b in found.balances)]) + "\n")
        histograms = [
            Counter(min(int(s.balance / BIN), bins - 1) for s in b.sites)
            for b in found.balances
        ]
        for index in range(bins):
            sink.write(
                "\t".join([f"{index * BIN:.2f}", *(str(h[index]) for h in histograms)])
                + "\n"
            )
    summary = {
        "species": found.species,
        "declared": found.declared,
        "ploidy": found.ploidy,
        "balance": {
            b.source: {
                "sites": len(b.sites),
                "per_kb": round(b.per_kb, 4),
                "ploidy": b.ploidy,
                "fits": {
                    str(f.ploidy): {
                        "log_likelihood": round(f.log_likelihood, 2),
                        "bic": round(f.bic, 2),
                        "noise": round(f.noise, 4),
                    }
                    for f in b.fits
                },
            }
            for b in found.balances
        },
        "smudgeplot": None
        if found.smudge is None
        else {
            "smudge": found.smudge.name,
            "ploidy": found.smudge.ploidy,
            "share": round(found.smudge.share, 4),
        },
        "depth": {c.source: {"median": round(c.median, 2)} for c in found.copies},
        "aneuploid": [
            {
                "sequence": s.name,
                "call": found.aneuploidy(s.name),
                "copies": {
                    c.source: round(c.copies[s.name], 2)
                    for c in found.copies
                    if s.name in c.copies
                },
            }
            for s in found.aneuploid
        ],
        "organelles": {
            s.name: {
                c.source: round(c.copies[s.name], 1)
                for c in found.copies
                if s.name in c.copies
            }
            for s in found.sequences
            if s.role == "organelle"
        },
    }
    paths["json"].write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    heterozygosity = max((b.per_kb for b in found.balances), default=None)
    lines = [
        "# id: 'plexembler_ploidy'",
        "# section_name: 'Ploidy'",
        "# description: 'Each species'' ploidy from its allele balance and "
        "Smudgeplot, its heterozygous sites per kb, and its chromosomes gained or "
        "lost (plexembler ploidy).'",
        "# plot_type: 'table'",
        "# pconfig:",
        "#     id: 'plexembler_ploidy_table'",
        "#     namespace: 'plexembler'",
        "Sample\tDeclared\tAllele balance\tSmudgeplot\tHeterozygous per kb\t"
        "Aneuploid chromosomes",
        "\t".join(
            [
                found.species,
                "NA" if found.declared is None else str(found.declared),
                ",".join(f"{b.source}:{b.ploidy}" for b in found.balances) or "NA",
                "NA" if found.smudge is None else str(found.smudge.ploidy),
                _number(heterozygosity, 3),
                str(len(found.aneuploid)),
            ]
        ),
    ]
    paths["multiqc"].write_text("\n".join(lines) + "\n", encoding="utf-8")
    return paths
