"""`plexembler junctions`: each join of a genome's scaffolds, scored by its Hi-C pairs."""

import math
import random
from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.junctions import (
    Decay,
    Expectation,
    Lift,
    bin_edges,
    bin_of,
    position_pairs_within,
    read_agp,
    score,
)

LENGTH = 40_000
GAP = 100

#: One scaffold of three contigs: A and B truly neighbours, B and C not (a
#: misjoin); and an unplaced contig alone.
AGP = "\n".join(
    "\t".join(str(c) for c in row)
    for row in [
        ("Scer_chr01", 1, LENGTH, 1, "W", "Scer_a", 1, LENGTH, "+"),
        ("Scer_chr01", LENGTH + 1, LENGTH + GAP, 2, "N", GAP, "scaffold", "yes", "proximity_ligation"),
        ("Scer_chr01", LENGTH + GAP + 1, 2 * LENGTH + GAP, 3, "W", "Scer_b", 1, LENGTH, "+"),
        ("Scer_chr01", 2 * LENGTH + GAP + 1, 2 * LENGTH + 2 * GAP, 4, "N", GAP, "scaffold", "yes", "proximity_ligation"),
        ("Scer_chr01", 2 * LENGTH + 2 * GAP + 1, 3 * LENGTH + 2 * GAP, 5, "W", "Scer_c", 1, LENGTH, "-"),
        ("Scer_unplaced_01", 1, 5_000, 1, "W", "Scer_d", 1, 5_000, "+"),
    ]
)  # fmt: skip


def molecule_pairs(rng, length, n):
    """Pairs on one molecule ``length`` long, their distance log-uniform."""
    for _ in range(n):
        distance = int(10 ** rng.uniform(1, math.log10(length)))
        start = rng.randrange(0, length - distance)
        yield start, start + distance


def pairs_file(
    path: Path,
    seed: int = 1,
    n: int = 30_000,
    hidden: tuple[int, int] | None = None,
    extra: list[str] | None = None,
) -> Path:
    """The pairs of AGP's layout: A and B one molecule, C another. Without the
    pairs with a mate in ``hidden`` (1-based, end excluded), which no mate is
    placed in, as in a repeat; and with the ``extra`` lines."""
    rng = random.Random(seed)
    lines = [
        "## pairs format v1.0",
        "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type",
    ]

    def to_genome(position):
        """A and B, one molecule: B after A's gap."""
        return position + 1 if position < LENGTH else position + GAP + 1

    for i, (x, y) in enumerate(molecule_pairs(rng, 2 * LENGTH, 2 * n)):
        one, two = to_genome(x), to_genome(y)
        if hidden and (hidden[0] <= one < hidden[1] or hidden[0] <= two < hidden[1]):
            continue
        lines.append(f"r{i}\tScer_chr01\t{one}\tScer_chr01\t{two}\t+\t-\tUU")
    offset = 2 * LENGTH + 2 * GAP + 1
    for i, (x, y) in enumerate(molecule_pairs(rng, LENGTH, n)):
        lines.append(
            f"c{i}\tScer_chr01\t{x + offset}\tScer_chr01\t{y + offset}\t+\t-\tUU"
        )
    # A pair between chromosomes, and one in a gap: neither counts.
    lines.append("t\tScer_chr01\t10\tScer_unplaced_01\t10\t+\t-\tUU")
    lines.append(f"g\tScer_chr01\t{LENGTH + 5}\tScer_chr01\t{LENGTH + 500}\t+\t-\tUU")
    lines += extra or []
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


def on_contigs(pairs: Path, agp: Path, path: Path) -> Path:
    """The pairs of ``pairs_file``, each mate on its contig: where an aligner
    would have put it on the contigs the AGP lays out."""
    layout = read_agp(agp)

    def where(scaffold, position):
        for c in layout.components.get(scaffold, []):
            if c.start < position <= c.end:
                offset = position - 1 - c.start
                if c.orientation == "-":
                    return c.name, c.contig_end - offset
                return c.name, c.contig_start + offset + 1
        return None

    lines = []
    for line in pairs.read_text().splitlines():
        if line.startswith("#"):
            lines.append(line)
            continue
        fields = line.split("\t")
        one, two = where(fields[1], int(fields[2])), where(fields[3], int(fields[4]))
        if one and two:
            fields[1], fields[2] = one[0], str(one[1])
            fields[3], fields[4] = two[0], str(two[1])
            lines.append("\t".join(fields))
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


@pytest.fixture
def agp(tmp_path: Path) -> Path:
    path = tmp_path / "Scer.agp"
    path.write_text("##agp-version\t2.1\n" + AGP + "\n", encoding="ascii")
    return path


def test_bins_and_position_pairs():
    assert bin_of(5) == 0
    assert bin_of(10) == 1
    assert bin_of(100) == 11
    low, high = bin_edges(11)
    assert bin_of(low) == 11 and bin_of(high) == 12
    # Every distance 1 to 4 apart in 5 bases: 4 + 3 + 2 + 1.
    assert position_pairs_within(5, 1, 5) == 10
    assert position_pairs_within(5, 5, 9) == 0


def test_expected_from_a_flat_decay():
    """A decay of one pair per pair of positions expects every pair across:
    each pair of bins (1 kb, the last one shorter) its pairs of positions, none
    for a bin whose pairs do not count."""
    decay = Decay()
    for index in range(60):
        decay.pairs[index] = 1
        decay.positions[index] = 1
    expectation = Expectation(decay, 6_000)
    assert expectation.across(30, 40, [1.0], [1.0]) == pytest.approx(30 * 40)
    assert expectation.across(2_500, 3_000, [1.0] * 3, [1.0] * 3) == pytest.approx(
        2_500 * 3_000
    )
    assert expectation.across(2_500, 3_000, [0.0, 1.0, 1.0], [1.0, 0.0, 1.0]) == (
        pytest.approx(1_500 * 2_000)
    )


def test_a_join_and_a_misjoin(agp, tmp_path: Path):
    layout = read_agp(agp)
    assert [c.name for c in layout.components["Scer_chr01"]] == [
        "Scer_a",
        "Scer_b",
        "Scer_c",
    ]
    found = score(agp, pairs_file(tmp_path / "Scer.pairs"), window=10_000)
    assert [(j.left.name, j.right.name) for j in found] == [
        ("Scer_a", "Scer_b"),
        ("Scer_b", "Scer_c"),
    ]
    join, misjoin = found
    assert join.verdict == "supported"
    assert 0.7 < join.ratio < 1.3
    assert misjoin.observed == 0
    assert misjoin.verdict == "unsupported"


def test_the_lift(tmp_path: Path):
    """A contig's position on its scaffold: either way round, and on each piece
    of a contig the scaffolder broke in two."""
    path = tmp_path / "broken.agp"
    rows = [
        ("scaffold_1", 1, 100, 1, "W", "ctg1", 1, 100, "+"),
        ("scaffold_1", 101, 200, 2, "U", 100, "scaffold", "yes", "proximity_ligation"),
        ("scaffold_1", 201, 250, 3, "W", "ctg2", 51, 100, "-"),
        ("scaffold_2", 1, 50, 1, "W", "ctg2", 1, 50, "+"),
    ]  # fmt: skip
    path.write_text("\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    lift = Lift(read_agp(path))
    assert lift("ctg1", 0) == ("scaffold_1", 0)
    assert lift("ctg1", 99) == ("scaffold_1", 99)
    assert lift("ctg1", 100) is None  # past the contig's part
    assert lift("ctg2", 0) == ("scaffold_2", 0)
    assert lift("ctg2", 49) == ("scaffold_2", 49)
    assert lift("ctg2", 50) == (
        "scaffold_1",
        249,
    )  # reversed: its part's first base last
    assert lift("ctg2", 99) == ("scaffold_1", 200)
    assert lift("ctg3", 10) is None


def test_the_joins_scored_from_pairs_on_the_contigs(agp, tmp_path: Path):
    """The pairs on the contigs, placed through the AGP, score the joins as
    the same pairs on the scaffolds do."""
    pairs = pairs_file(tmp_path / "Scer.pairs")
    contigs = on_contigs(pairs, agp, tmp_path / "Scer.contigs.pairs")
    assert "Scer_c\t" in contigs.read_text()
    on_scaffolds = score(agp, pairs, window=10_000)
    lifted = score(agp, contigs, window=10_000, on_contigs=True)
    assert [(j.observed, j.verdict) for j in lifted] == [
        (j.observed, j.verdict) for j in on_scaffolds
    ]
    # The same, but for the one mate of the pair in a gap, which only the
    # scaffolds' pairs hold (it counts in the genome's mean coverage).
    assert [j.expected for j in lifted] == pytest.approx(
        [j.expected for j in on_scaffolds], rel=1e-4
    )
    # Pairs on the scaffolds are not on the contigs: none is placed.
    assert {j.verdict for j in score(agp, pairs, on_contigs=True)} == {"thin"}


def test_a_join_between_repeats(agp, tmp_path: Path):
    """A true join whose contigs end in 6 kb where no mate is placed (a repeat
    whose copies all assembled): judged on the rest of the window, it is
    supported, as without the repeats."""
    hidden = (LENGTH - 6_000 + 1, LENGTH + GAP + 6_000 + 1)
    pairs = pairs_file(tmp_path / "Scer.pairs", hidden=hidden)
    join, misjoin = score(agp, pairs, window=10_000)
    assert join.verdict == "supported"
    assert 0.7 < join.ratio < 1.3
    assert join.left_seen == pytest.approx(0.4) and join.right_seen == pytest.approx(
        0.4
    )
    assert misjoin.verdict == "unsupported"


def test_a_misjoin_through_a_collapsed_repeat(agp, tmp_path: Path):
    """A misjoin whose right contig starts in a collapsed repeat: its 2 kb hold
    four times the mates, some of them across the misjoin (another copy's
    contacts). They do not count: the misjoin stays unsupported."""
    start = 2 * LENGTH + 2 * GAP + 1  # C's first base
    rng = random.Random(7)
    extra = [
        f"x{i}\tScer_chr01\t{start + rng.randrange(2_000)}\tScer_unplaced_01\t{1 + rng.randrange(5_000)}\t+\t-\tUU"
        for i in range(9_000)
    ]
    extra += [
        f"y{i}\tScer_chr01\t{start - GAP - 1 - rng.randrange(2_000)}\tScer_chr01\t{start + rng.randrange(2_000)}\t+\t-\tUU"
        for i in range(600)
    ]  # fmt: skip
    pairs = pairs_file(tmp_path / "Scer.pairs", extra=extra)
    _, misjoin = score(agp, pairs, window=10_000)
    assert misjoin.verdict == "unsupported"
    assert misjoin.observed < 20
    assert misjoin.right_seen == pytest.approx(0.8)


def decaying_pairs(rng, length, n):
    """Pairs on one molecule ``length`` long, each mate's partner a
    log-uniform distance away on either side: the pairs of two positions
    fewer the farther apart they are, as along a chromosome (those that fall
    off the molecule left out)."""
    for _ in range(n):
        start = rng.randrange(length)
        end = start + rng.choice((-1, 1)) * int(
            10 ** rng.uniform(1, math.log10(length))
        )
        if 0 <= end < length:
            yield min(start, end), max(start, end)


def two_contigs(
    tmp_path: Path,
    right: str,
    length: int = 60_000,
    hidden: tuple[int, int] | None = None,
) -> tuple[Path, Path]:
    """A scaffold of two contigs that are one molecule, the first then the
    second, laid with the second ``right`` (+ or -); and its pairs on the
    contigs, without those with a mate in ``hidden`` (the second contig's
    positions, 1-based, end excluded), as in a repeat no mate maps to."""
    agp = tmp_path / "two.agp"
    rows = [
        ("scaffold_1", 1, length, 1, "W", "ctg_a", 1, length, "+"),
        ("scaffold_1", length + 1, length + GAP, 2, "U", GAP, "scaffold", "yes", "proximity_ligation"),
        ("scaffold_1", length + GAP + 1, 2 * length + GAP, 3, "W", "ctg_b", 1, length, right),
    ]  # fmt: skip
    agp.write_text("\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    rng = random.Random(3)
    lines = ["## pairs format v1.0"]
    for i, (x, y) in enumerate(decaying_pairs(rng, 2 * length, 200_000)):
        one = ("ctg_a", x + 1) if x < length else ("ctg_b", x - length + 1)
        two = ("ctg_a", y + 1) if y < length else ("ctg_b", y - length + 1)
        if hidden and any(
            name == "ctg_b" and hidden[0] <= position < hidden[1]
            for name, position in (one, two)
        ):
            continue
        lines.append(f"r{i}\t{one[0]}\t{one[1]}\t{two[0]}\t{two[1]}\t+\t-\tUU")
    pairs = tmp_path / "two.pairs"
    pairs.write_text("\n".join(lines) + "\n", encoding="ascii")
    return agp, pairs


def test_a_contig_laid_reversed(tmp_path: Path, plain):
    """The second contig laid the wrong way round: its far end, 40 to 80 kb
    from the first contig's end, has pairs across the join at a quarter of
    those expected, which the ratio alone would support. Reversed, the
    contig fits its pairs four times better: the join is unsupported, and
    the log says how it fits reversed."""
    agp, pairs = two_contigs(tmp_path, "-")
    (join,) = score(agp, pairs, window=20_000, on_contigs=True)
    assert join.ratio > 0.2
    assert join.flip == "right"
    assert join.flip_ratio > 0.8 and join.flip_ratio > 2 * join.ratio
    assert join.verdict == "unsupported"
    outdir = tmp_path / "out"
    arguments = ["junctions", str(pairs), "-a", str(agp), "-p", "Scer", "-o", str(outdir), "--contigs"]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    row = (outdir / "Scer.junctions.tsv").read_text().splitlines()[1].split("\t")
    assert row[7] == "unsupported" and row[10] == "right"
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "are expected with ctg_b reversed" in log


def test_a_true_join_fits_best_as_laid(tmp_path: Path):
    """The same contigs laid rightly: the join is supported, each other
    orientation (a contig's far end, two windows away or more) fitting its
    pairs far worse; and contigs shorter than two windows are not tried
    reversed."""
    agp, pairs = two_contigs(tmp_path, "+")
    (join,) = score(agp, pairs, window=20_000, on_contigs=True)
    assert join.verdict == "supported"
    assert 0.8 < join.ratio < 1.2
    assert join.flip_ratio < join.ratio / 2
    (wide,) = score(agp, pairs, window=40_000, on_contigs=True)
    assert wide.verdict == "supported"
    assert wide.flip == "" and math.isnan(wide.flip_ratio)


@pytest.mark.parametrize(
    ("length", "right", "verdict"),
    [
        (100_000, "-", "unsupported"),
        (100_000, "+", "thin"),
        (40_000, "+", "thin"),
        (60_000, "-", "thin"),
    ],
)
def test_a_join_whose_end_is_a_repeat(tmp_path: Path, length, right, verdict):
    """The second contig's end at the join a repeat: none of its window's
    mates placed, none of its bins counted, the join too thin to judge as
    laid. Laid the wrong way round, and five windows long or more, its far
    end fits its pairs as a neighbour's would (above 1), which a true join's
    far end does not (0.16 at five windows): the join is unsupported (the
    benchmark's easy set, Spar's planted inversion, its side at the join
    chrIII's end, shared with chrVI's). A true join stays thin, and is kept,
    its contigs however short: at two windows, its far end fits at 0.62. A
    shorter reversed contig stays thin too: its far end alone cannot tell."""
    hidden = (1, 20_001) if right == "+" else (length - 20_000 + 1, length + 1)
    agp, pairs = two_contigs(tmp_path, right, length=length, hidden=hidden)
    (join,) = score(agp, pairs, window=20_000, on_contigs=True)
    assert join.expected == 0 and join.right_seen == 0
    assert join.flip == "right"
    assert (join.flip_ratio > 1) == (right == "-")
    assert join.verdict == verdict


def test_the_command_says_why_a_thin_join_is_unsupported(tmp_path: Path):
    """The log of a join too thin to judge as laid, unsupported by its other
    orientation: its pairs across reversed, as for any join judged so."""
    agp, pairs = two_contigs(tmp_path, "-", length=100_000, hidden=(80_001, 100_001))
    outdir = tmp_path / "out"
    arguments = ["junctions", str(pairs), "-a", str(agp), "-p", "Scer", "-o", str(outdir), "--contigs"]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    row = (outdir / "Scer.junctions.tsv").read_text().splitlines()[1].split("\t")
    assert row[6] == "NA" and row[7] == "unsupported" and row[10] == "right"
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "0 pairs across, 0 expected;" in log
    assert "are expected with ctg_b reversed" in log


def test_too_few_pairs_to_judge(agp, tmp_path: Path):
    found = score(agp, pairs_file(tmp_path / "Scer.pairs", n=20), window=1_000)
    assert {j.verdict for j in found} == {"thin"}


def test_a_bad_agp(tmp_path: Path):
    bad = tmp_path / "bad.agp"
    bad.write_text("Scer_chr01\t1\t10\t1\tW\n", encoding="ascii")
    with pytest.raises(ValueError, match="5 columns"):
        read_agp(bad)


def test_the_command(agp, tmp_path: Path, plain):
    pairs = pairs_file(tmp_path / "Scer.pairs")
    outdir = tmp_path / "out"
    arguments = ["junctions", str(pairs), "-a", str(agp), "-p", "Scer", "-o", str(outdir), "-w", "10000"]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    table = (outdir / "Scer.junctions.tsv").read_text().splitlines()
    assert table[0].split("\t") == [
        "scaffold",
        "position",
        "left_contig",
        "right_contig",
        "observed",
        "expected",
        "ratio",
        "verdict",
        "left_seen",
        "right_seen",
        "flip",
        "flip_ratio",
        "left_telomere",
        "right_telomere",
        "centromeres",
    ]
    assert table[2].split("\t")[7:] == [
        "unsupported", "1.00", "1.00", "left", "0.000", "NA", "NA", "NA"
    ]  # fmt: skip
    multiqc = (outdir / "Scer.junctions_mqc.tsv").read_text()
    assert "Scer\t2\t1\t1\t0" in multiqc
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "the join of Scer_b and Scer_c" in log
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    broken = tmp_path / "broken.agp"
    broken.write_text("Scer_chr01\t1\n", encoding="ascii")
    bad = CliRunner().invoke(
        cli, [*arguments[:3], str(broken), *arguments[4:], "--force"]
    )
    assert bad.exit_code == 1
    assert "columns" in plain(bad.output)
    contigs = on_contigs(pairs, agp, tmp_path / "Scer.contigs.pairs")
    lifted = CliRunner().invoke(
        cli, [arguments[0], str(contigs), *arguments[2:], "--contigs", "--force"]
    )
    assert lifted.exit_code == 0, lifted.output
    assert (outdir / "Scer.junctions.tsv").read_text().splitlines() == table


def telomere_table(path: Path, rows: list[tuple[str, int, int, int]]) -> Path:
    """A table of ``plexembler telomeres``: each contig's length and its
    telomeres at its start and at its end."""
    lines = ["sequence\tlength_bp\tleft_bp\tright_bp\ttelomeres\tinternal\tfusions"]
    lines += [
        f"{name}\t{length}\t{left}\t{right}\tNA\t0\t0"
        for name, length, left, right in rows
    ]
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


def test_a_join_of_two_telomeres_is_unsupported(agp, tmp_path: Path):
    """A and B, truly neighbours by their pairs, each with a telomere at the end
    the join meets: two chromosome ends, joined, whatever the pairs. C is laid
    reversed: its start meets B's end, and its own start's telomere counts."""
    pairs = pairs_file(tmp_path / "Scer.pairs")
    table = telomere_table(
        tmp_path / "Scer.telomeres.tsv",
        [
            ("Scer_a", LENGTH, 300, 250),
            ("Scer_b", LENGTH, 280, 0),
            ("Scer_c", LENGTH, 0, 0),
        ],
    )
    from plexembler.telomeres import read_table

    found = score(agp, pairs, window=10_000, telomeres=read_table(table))
    first, second = found
    assert (first.left_telomere, first.right_telomere) == (250, 280)
    assert first.telomeres and first.verdict == "unsupported"
    assert (second.left_telomere, second.right_telomere) == (0, 0)
    assert not second.telomeres
    # A telomere on one side alone does not tell: the pairs do.
    one = telomere_table(tmp_path / "one.tsv", [("Scer_a", LENGTH, 0, 250)])
    found = score(agp, pairs, window=10_000, telomeres=read_table(one))
    assert found[0].verdict == "supported" and found[0].left_telomere == 250


def test_a_telomere_at_the_far_end_or_of_a_part_does_not_count(tmp_path: Path):
    """A contig laid reversed brings its start to the join; a part of a contig
    that stops short of its end has none of its telomere at the join."""
    from plexembler.junctions import Component, telomere_at

    ends = {"ctg": (1_000, 120, 90)}
    whole = Component(0, 1_000, "ctg", 0, 1_000, "+")
    assert telomere_at(whole, "right", ends) == 90
    assert telomere_at(whole, "left", ends) == 120
    reversed_ = Component(0, 1_000, "ctg", 0, 1_000, "-")
    assert telomere_at(reversed_, "right", ends) == 120
    assert telomere_at(reversed_, "left", ends) == 90
    part = Component(0, 600, "ctg", 0, 600, "+")
    assert telomere_at(part, "right", ends) == 0
    assert telomere_at(part, "left", ends) == 120
    assert telomere_at(Component(0, 10, "other"), "left", ends) == 0


def test_the_command_with_telomeres(agp, tmp_path: Path, plain):
    pairs = pairs_file(tmp_path / "Scer.pairs")
    table = telomere_table(
        tmp_path / "Scer.telomeres.tsv",
        [("Scer_a", LENGTH, 0, 250), ("Scer_b", LENGTH, 280, 0)],
    )
    outdir = tmp_path / "out"
    arguments = ["junctions", str(pairs), "-a", str(agp), "-p", "Scer", "-o", str(outdir), "-w", "10000", "-t", str(table)]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    rows = [
        r.split("\t") for r in (outdir / "Scer.junctions.tsv").read_text().splitlines()
    ]
    assert rows[1][7] == "unsupported" and rows[1][12:] == ["250", "280", "NA"]
    assert rows[2][12:] == ["0", "0", "NA"]
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert (
        "joins two chromosome ends, a telomere on each side (250 and 280 bases)" in log
    )
    bad = tmp_path / "bad.tsv"
    bad.write_text("sequence\tlength_bp\n", encoding="ascii")
    result = CliRunner().invoke(cli, [*arguments[:-1], str(bad), "--force"])
    assert result.exit_code == 1 and "no column left_bp" in plain(result.output)


def test_the_command_with_centromeres(agp, tmp_path: Path):
    """Scer_chr01 holds two centromeres, in Scer_a and in Scer_b: the join
    between them, supported by its pairs, is the likeliest fusion there, the
    only one, and cut."""
    pairs = pairs_file(tmp_path / "Scer.pairs")
    table = tmp_path / "scaffolds.centromeres.tsv"
    table.write_text(
        "sequence\tlength_bp\tstart\tend\tposition\tresolution_bp\tagree\t"
        "enrichment\tsecond_peak\tsecond_position\tverdict\n"
        "Scer_chr01\t120200\t5000\t15000\t10000\t10000\t1.00\t5.00\t0.90\t"
        "50000\tdicentric\n",
        encoding="ascii",
    )
    outdir = tmp_path / "out"
    arguments = ["junctions", str(pairs), "-a", str(agp), "-p", "Scer", "-o", str(outdir), "-w", "10000", "-c", str(table)]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    rows = [
        r.split("\t") for r in (outdir / "Scer.junctions.tsv").read_text().splitlines()
    ]
    assert [(r[7], r[14]) for r in rows[1:]] == [
        ("unsupported", "cut"),
        ("unsupported", "no"),
    ]
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert (
        "the join of Scer_a and Scer_b at 40000 lies between the scaffold's two "
        "centromeres, the likeliest fusion there" in log
    )
