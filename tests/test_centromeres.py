"""`plexembler centromeres`: each chromosome's centromere, from its Hi-C contacts."""

import random
from pathlib import Path
from typing import ClassVar

import pytest
from click.testing import CliRunner

from plexembler.centromeres import (
    MAX_BINS,
    Centromere,
    bin_size,
    find,
    read_chromosomes,
    read_lengths,
    read_table,
    write_outputs,
)
from plexembler.cli import cli
from plexembler.junctions import Component, Junction, between_centromeres

#: Four chromosomes: their lengths and centromeres.
CHROMOSOMES = {
    "Scer_chr01": (400_000, 140_000),
    "Scer_chr02": (300_000, 210_000),
    "Scer_chr03": (500_000, 250_000),
    "Scer_chr04": (350_000, 90_000),
}


def simulate(
    path: Path,
    chromosomes: dict[str, tuple[int, int]] = CHROMOSOMES,
    n: int = 40_000,
    trans: float = 0.3,
    rabl: float = 0.4,
    telomeric: float = 0.0,
    seed: int = 1,
    place=None,
) -> Path:
    """A species' pairs, as pairtools writes them: within a chromosome, at a
    distance log-uniform from 1 kb; between two, ``rabl`` of them near both
    centromeres (the Rabl configuration), ``telomeric`` near both ends (the
    telomeres' clusters), the rest anywhere. ``place`` moves each mate (a
    chromosome and a 1-based position) where the file holds it: fused, or on
    its contigs."""
    rng = random.Random(seed)
    names = list(chromosomes)
    weights = [length for length, _ in chromosomes.values()]

    def near(name: str, centre: int) -> int:
        length = chromosomes[name][0]
        return min(length - 1, max(0, int(rng.gauss(centre, 12_000))))

    def end(name: str) -> int:
        length = chromosomes[name][0]
        offset = int(rng.expovariate(1 / 15_000))
        return (
            min(length - 1, offset)
            if rng.random() < 0.5
            else max(0, length - 1 - offset)
        )

    rows = []
    for i in range(n):
        if rng.random() < trans:
            one, two = rng.sample(names, 2)
            kind = rng.random()
            if kind < rabl:
                x, y = near(one, chromosomes[one][1]), near(two, chromosomes[two][1])
            elif kind < rabl + telomeric:
                x, y = end(one), end(two)
            else:
                x = rng.randrange(chromosomes[one][0])
                y = rng.randrange(chromosomes[two][0])
        else:
            one = two = rng.choices(names, weights)[0]
            length = chromosomes[one][0]
            # A mate anywhere, the other a log-uniform distance away on either
            # side, reflected off the ends: every bin as covered.
            x = rng.randrange(length)
            y = x + rng.choice((-1, 1)) * int(10 ** rng.uniform(3, 5.5))
            y = abs(y) % (2 * length)
            y = min(y, 2 * length - 1 - y)
        first, second = (one, x + 1), (two, y + 1)
        if place is not None:
            first, second = place(*first), place(*second)
        rows.append(f"r{i}\t{first[0]}\t{first[1]}\t{second[0]}\t{second[1]}\t+\t-")
    sizes = {name: length for name, (length, _) in chromosomes.items()}
    if place is not None:
        sizes = place.sizes
    lines = ["## pairs format v1.0"]
    lines += [f"#chromsize: {name} {length}" for name, length in sizes.items()]
    lines += ["#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2", *rows]
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path


class Fusion:
    """chr01 and chr02 joined end to end, as one sequence named chr01."""

    sizes: ClassVar[dict[str, int]] = {
        "Scer_chr01": 700_000,
        "Scer_chr03": 500_000,
        "Scer_chr04": 350_000,
    }

    def __call__(self, name: str, position: int) -> tuple[str, int]:
        if name == "Scer_chr02":
            return "Scer_chr01", 400_000 + position
        return name, position


def test_each_centromere_found(tmp_path: Path):
    pairs = simulate(tmp_path / "Scer.pairs")
    kept, tried = find(pairs, 10_000)
    assert kept is not None and tried[-1] is kept
    assert kept.resolution == 10_000 and kept.agree == 1.0
    for centromere in kept.centromeres:
        length, centre = CHROMOSOMES[centromere.sequence]
        assert centromere.length == length
        assert abs(centromere.position - centre) <= 15_000
        assert centromere.start <= centre < centromere.end
        assert centromere.verdict == "centromere"
        assert centromere.enrichment > 2
        assert centromere.second_peak < 0.6


def test_the_telomeres_clusters_do_not_draw_the_search(tmp_path: Path):
    """The ends cluster as strongly as the centromeres: the search leaves the
    ends out."""
    pairs = simulate(tmp_path / "Scer.pairs", rabl=0.3, telomeric=0.4)
    kept, _ = find(pairs, 10_000)
    assert kept is not None
    for centromere in kept.centromeres:
        assert abs(centromere.position - CHROMOSOMES[centromere.sequence][1]) <= 15_000


def test_no_rabl_no_centromere(tmp_path: Path):
    pairs = simulate(tmp_path / "Scer.pairs", rabl=0.0)
    kept, tried = find(pairs, 10_000)
    assert kept is None
    assert [search.resolution for search in tried] == [10_000, 20_000, 50_000]
    assert not any(search.kept for search in tried)


def test_two_chromosomes_joined_hold_two_centromeres(tmp_path: Path):
    pairs = simulate(tmp_path / "Scer.pairs", place=Fusion())
    kept, _ = find(pairs, 10_000)
    assert kept is not None
    fused = next(c for c in kept.centromeres if c.sequence == "Scer_chr01")
    assert fused.verdict == "dicentric" and fused.second_position is not None
    found = sorted((fused.position, fused.second_position))
    assert abs(found[0] - 140_000) <= 15_000
    assert abs(found[1] - (400_000 + 210_000)) <= 15_000
    others = [c for c in kept.centromeres if c.sequence != "Scer_chr01"]
    assert {c.verdict for c in others} == {"centromere"}


def test_the_scaffolds_through_their_agp(tmp_path: Path):
    """The pairs on contigs, placed on their scaffolds: chr01 in two contigs,
    the second reversed; the others whole."""
    agp = tmp_path / "Scer.agp"
    rows = [
        ("scaffold_1", 1, 200_000, 1, "W", "ctg1", 1, 200_000, "+"),
        ("scaffold_1", 200_001, 200_100, 2, "N", 100, "scaffold", "yes", "proximity_ligation"),
        ("scaffold_1", 200_101, 400_100, 3, "W", "ctg2", 1, 200_000, "-"),
        ("scaffold_2", 1, 300_000, 1, "W", "ctg3", 1, 300_000, "+"),
        ("scaffold_3", 1, 500_000, 1, "W", "ctg4", 1, 500_000, "+"),
        ("scaffold_4", 1, 350_000, 1, "W", "ctg5", 1, 350_000, "+"),
    ]  # fmt: skip
    agp.write_text(
        "\n".join("\t".join(str(c) for c in row) for row in rows) + "\n",
        encoding="ascii",
    )
    contigs = {"Scer_chr02": "ctg3", "Scer_chr03": "ctg4", "Scer_chr04": "ctg5"}

    def on_contigs(name: str, position: int) -> tuple[str, int]:
        if name != "Scer_chr01":
            return contigs[name], position
        if position <= 200_000:
            return "ctg1", position
        # The second contig, laid reversed: its own position counts from the end.
        return "ctg2", 400_001 - position

    on_contigs.sizes = {  # type: ignore[attr-defined]
        "ctg1": 200_000,
        "ctg2": 200_000,
        "ctg3": 300_000,
        "ctg4": 500_000,
        "ctg5": 350_000,
    }
    pairs = simulate(tmp_path / "Scer.contigs.pairs", place=on_contigs)
    kept, _ = find(pairs, 10_000, agp=agp)
    assert kept is not None
    found = {c.sequence: c for c in kept.centromeres}
    assert set(found) == {"scaffold_1", "scaffold_2", "scaffold_3", "scaffold_4"}
    assert found["scaffold_1"].length == 400_100
    assert abs(found["scaffold_1"].position - 140_000) <= 15_000
    assert abs(found["scaffold_3"].position - 250_000) <= 15_000


def test_the_sequences_searched(tmp_path: Path):
    """The chromosomes of a table of names, or the sequences long enough; and
    their lengths given."""
    pairs = simulate(tmp_path / "Scer.pairs")
    names = tmp_path / "Scer.names.tsv"
    names.write_text(
        "name\toriginal_name\tlength_bp\trole\n"
        + "".join(
            f"{n}\tscaffold\t{v[0]}\tchromosome\n" for n, v in CHROMOSOMES.items()
        )
        + "Scer_chrM\tctg9\t80000\torganelle\n",
        encoding="ascii",
    )
    assert read_chromosomes(names) == set(CHROMOSOMES)
    kept, _ = find(pairs, 10_000, chromosomes=read_chromosomes(names))
    assert kept is not None and len(kept.centromeres) == 4
    kept, _ = find(pairs, 10_000, min_length=450_000)
    assert kept is None  # one sequence alone is that long: nothing to compare
    sizes = read_lengths(pairs)
    kept, _ = find(pairs, 10_000, sizes=sizes)
    assert kept is not None and len(kept.centromeres) == 4
    bad = tmp_path / "bad.tsv"
    bad.write_text("name\tlength\n", encoding="ascii")
    with pytest.raises(ValueError, match="name and role"):
        read_chromosomes(bad)
    bare = tmp_path / "bare.pairs"
    bare.write_text("r1\tchr1\t10\tchr2\t20\t+\t-\n", encoding="ascii")
    with pytest.raises(ValueError, match="#chromsize"):
        find(bare, 10_000)


def test_a_large_genome_binned_coarser():
    assert bin_size({"a": 1_000_000}, 10_000) == 10_000
    large = {"a": 40_000_000, "b": 20_000_000}
    size = bin_size(large, 10_000)
    assert size % 1_000 == 0 and sum(large.values()) / size <= MAX_BINS


def test_the_table_and_its_bed(tmp_path: Path):
    pairs = simulate(tmp_path / "Scer.pairs", place=Fusion())
    kept, _ = find(pairs, 10_000)
    write_outputs(kept, tmp_path, "Scer")
    table = (tmp_path / "Scer.centromeres.tsv").read_text().splitlines()
    assert table[0].split("\t") == [
        "sequence",
        "length_bp",
        "start",
        "end",
        "position",
        "resolution_bp",
        "agree",
        "enrichment",
        "second_peak",
        "second_position",
        "verdict",
    ]
    bed = [
        line.split("\t")
        for line in (tmp_path / "Scer.centromeres.bed").read_text().splitlines()
    ]
    assert [row[3] for row in bed if row[0] == "Scer_chr01"] == [
        "centromere",
        "centromere_second",
    ]
    assert {row[0] for row in bed} == {"Scer_chr01", "Scer_chr03", "Scer_chr04"}
    again = read_table(tmp_path / "Scer.centromeres.tsv")
    assert [(c.sequence, c.position, c.verdict) for c in again] == [
        (c.sequence, c.position, c.verdict) for c in kept.centromeres
    ]
    write_outputs(None, tmp_path / "none", "Scer")
    assert (
        len((tmp_path / "none" / "Scer.centromeres.tsv").read_text().splitlines()) == 1
    )
    assert (tmp_path / "none" / "Scer.centromeres.bed").read_text() == ""
    # None found: each sequence searched, its verdict none, read back as no
    # centromere.
    flat = simulate(tmp_path / "flat.pairs", rabl=0.0)
    kept, tried = find(flat, 10_000)
    assert kept is None
    write_outputs(kept, tmp_path / "flat", "Scer", tried)
    rows = [
        line.split("\t")
        for line in (tmp_path / "flat" / "Scer.centromeres.tsv")
        .read_text()
        .splitlines()
    ]
    assert [row[0] for row in rows[1:]] == [c.sequence for c in tried[0].centromeres]
    assert {row[-1] for row in rows[1:]} == {"none"} and rows[1][2] == "NA"
    assert read_table(tmp_path / "flat" / "Scer.centromeres.tsv") == []
    assert (tmp_path / "flat" / "Scer.centromeres.bed").read_text() == ""
    bad = tmp_path / "bad.tsv"
    bad.write_text("sequence\tposition\n", encoding="ascii")
    with pytest.raises(ValueError, match="second_position"):
        read_table(bad)


def test_a_verdict_read_back_as_written(tmp_path: Path):
    from plexembler.centromeres import Search

    # A second peak of 0.597, written 0.60, stays a centromere; an agreement
    # of 0.4975, written 0.50, stays uncertain.
    near = Centromere(
        "Scer_chr01",
        400_000,
        100_000,
        150_000,
        125_000,
        10_000,
        1.0,
        3.0,
        0.597,
        300_000,
    )
    doubtful = Centromere(
        "Scer_chr02", 400_000, 100_000, 150_000, 125_000, 10_000, 0.4975, 3.0, 0.1, None
    )
    assert (near.verdict, doubtful.verdict) == ("centromere", "uncertain")
    write_outputs(Search(10_000, [near, doubtful]), tmp_path, "Scer")
    again = read_table(tmp_path / "Scer.centromeres.tsv")
    assert [(c.second_peak, c.agree) for c in again] == [(0.6, 1.0), (0.1, 0.5)]
    assert [c.verdict for c in again] == ["centromere", "uncertain"]


def test_an_uncertain_centromere_left_out_of_the_bed(tmp_path: Path):
    from plexembler.centromeres import Search

    centromere = Centromere(
        "Scer_chr01", 400_000, 100_000, 150_000, 125_000, 10_000, 0.25, 1.5, 0.1, None
    )
    assert centromere.verdict == "uncertain"
    write_outputs(Search(10_000, [centromere]), tmp_path, "Scer")
    assert (tmp_path / "Scer.centromeres.bed").read_text() == ""
    assert "uncertain" in (tmp_path / "Scer.centromeres.tsv").read_text()


def test_the_command(tmp_path: Path, plain):
    pairs = simulate(tmp_path / "Scer.pairs", place=Fusion())
    outdir = tmp_path / "out"
    arguments = ["centromeres", str(pairs), "-p", "Scer", "-o", str(outdir)]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    assert (outdir / "Scer.centromeres.tsv").exists()
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "Scer: 3 centromeres of 3 sequences, in bins of 10 kb" in log
    assert "Scer_chr01: a second centromere" in log
    assert CliRunner().invoke(cli, arguments).exit_code == 1  # outputs exist
    flat = simulate(tmp_path / "flat.pairs", rabl=0.0)
    result = CliRunner().invoke(
        cli, ["centromeres", str(flat), "-p", "Scer", "-o", str(tmp_path / "flat")]
    )
    assert result.exit_code == 0, result.output
    log = next((tmp_path / "flat").glob("Scer.plexembler_*.log")).read_text()
    assert "no centromere found: at 10 kb, the centromeres' mean agreement" in log
    assert "out of the Rabl configuration" in log
    alone = simulate(tmp_path / "alone.pairs")
    result = CliRunner().invoke(cli, ["centromeres", str(alone), "-p", "Scer", "-o", str(tmp_path / "alone"), "--min-length", "450000"])  # fmt: skip
    assert result.exit_code == 0, result.output
    log = next((tmp_path / "alone").glob("Scer.plexembler_*.log")).read_text()
    assert "fewer than two sequences to search" in log
    bare = tmp_path / "bare.pairs"
    bare.write_text("r1\tchr1\t10\tchr2\t20\t+\t-\n", encoding="ascii")
    result = CliRunner().invoke(
        cli, ["centromeres", str(bare), "-p", "Scer", "-o", str(tmp_path / "bare")]
    )
    assert result.exit_code == 1
    assert "#chromsize" in plain(result.output)


def test_the_command_says_which_centromere_is_uncertain(tmp_path: Path, monkeypatch):
    from plexembler import centromeres

    sure = Centromere(
        "Scer_chr01", 400_000, 100_000, 150_000, 125_000, 10_000, 0.5, 1.5, 0.1, None
    )
    shaky = Centromere(
        "Scer_chr02", 300_000, 100_000, 150_000, 125_000, 10_000, 0.4, 1.5, 0.1, None
    )
    found = centromeres.Search(10_000, [sure, shaky])
    monkeypatch.setattr(centromeres, "find", lambda *args, **kwargs: (found, [found]))
    pairs = simulate(tmp_path / "Scer.pairs")
    result = CliRunner().invoke(
        cli, ["centromeres", str(pairs), "-p", "Scer", "-o", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    log = next(tmp_path.glob("Scer.plexembler_*.log")).read_text()
    assert "Scer_chr02: its centromere uncertain, at 125,000: 40 % of the other" in log


def junction(position: int, observed: int, expected: float, verdict: str) -> Junction:
    left = Component(position - 1_000, position, "left")
    right = Component(position + 100, position + 1_100, "right")
    return Junction("scaffold_1", left, right, observed, expected, verdict)


def test_the_fusion_between_two_centromeres_is_cut():
    dicentric = Centromere(
        "scaffold_1", 700_000, 120_000, 160_000, 140_000, 10_000, 1.0, 5.0, 0.9, 610_000
    )
    # A fusion between two chromosome ends: few pairs expected, fewer seen
    # (thin); the joins within the arms hold half their pairs or more.
    found = [
        junction(100_000, 50, 40.0, "supported"),  # before the first centromere
        junction(300_000, 30, 40.0, "supported"),
        junction(400_000, 2, 4.0, "thin"),
        junction(500_000, 20, 40.0, "supported"),
    ]
    between_centromeres(found, [dicentric])
    assert [j.centromeres for j in found] == ["no", "between", "cut", "between"]
    assert [j.verdict for j in found] == [
        "supported",
        "supported",
        "unsupported",
        "supported",
    ]
    # A fusion judged, far short of its pairs (12 of 40), before thin joins
    # inside an arm, whose few pairs, or none expected, tell little.
    found = [
        junction(300_000, 0, 0.0, "thin"),
        junction(400_000, 1, 4.0, "thin"),
        junction(500_000, 12, 40.0, "supported"),
    ]
    between_centromeres(found, [dicentric])
    assert [j.centromeres for j in found] == ["between", "between", "cut"]
    # A telomere on either side marks two chromosome ends joined: the fusion,
    # whatever its pairs.
    ends = junction(400_000, 3, 5.0, "thin")
    ends.right_telomere = 300
    found = [junction(300_000, 8, 40.0, "supported"), ends]
    between_centromeres(found, [dicentric])
    assert ends.centromeres == "cut" and ends.verdict == "unsupported"
    # Only thin joins: the one shortest of its pairs.
    found = [junction(300_000, 0, 0.0, "thin"), junction(400_000, 1, 6.0, "thin")]
    between_centromeres(found, [dicentric])
    assert [j.centromeres for j in found] == ["between", "cut"]
    # Unless one between them is unsupported already: it is the one cut.
    found = [
        junction(300_000, 1, 40.0, "unsupported"),
        junction(400_000, 2, 4.0, "thin"),
    ]
    between_centromeres(found, [dicentric])
    assert [j.verdict for j in found] == ["unsupported", "thin"]
    assert [j.centromeres for j in found] == ["between", "between"]
    # A join with no pair expected alone between them: it is the one cut.
    none = junction(450_000, 0, 0.0, "thin")
    between_centromeres([none], [dicentric])
    assert none.verdict == "unsupported" and none.centromeres == "cut"
    # One centromere cuts nothing.
    single = Centromere(
        "scaffold_1", 700_000, 120_000, 160_000, 140_000, 10_000, 1.0, 5.0, 0.2, 610_000
    )
    found = [junction(300_000, 30, 40.0, "supported")]
    between_centromeres(found, [single])
    assert found[0].verdict == "supported" and found[0].centromeres == "no"
