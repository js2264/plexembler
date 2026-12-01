"""`plexembler telomeres`: each sequence's telomeres, at its ends and inside it."""

import random
from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.telomeres import (
    Repeat,
    choose,
    ends,
    find,
    kmers,
    read_candidates,
    read_table,
    revcomp,
    scan,
    tally,
)

#: Budding yeast's telomeric repeat, its G-rich strand (tidk's ACACCC).
UNIT = "GGGTGT"


def background(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def tg(rng: random.Random, length: int) -> str:
    """Budding yeast's irregular TG1-3: the G-rich strand, at a chromosome's end."""
    tract = ""
    while len(tract) < length:
        tract += rng.choice(("TG", "TGG", "TGGG"))
    return tract[:length]


def chromosome(rng: random.Random, length: int, left: int, right: int) -> str:
    """A chromosome with telomeres ``left`` and ``right`` bases long: C1-3A at
    its start, TG1-3 at its end."""
    middle = background(rng, length - left - right)
    return revcomp(tg(rng, left)) + middle + tg(rng, right)


@pytest.fixture
def genome(tmp_path: Path) -> Path:
    rng = random.Random(7)
    records = {
        # T2T, its left telomere behind a ragged end of 30 bases.
        "Scer_chr01": background(rng, 30) + chromosome(rng, 20_000, 300, 250),
        # A telomere at its end alone; at its start, one pointing inwards.
        "Scer_chr02": tg(rng, 200) + chromosome(rng, 15_000, 0, 280),
        # Two chromosomes joined end to end, a scaffold's gap between them,
        # and an interstitial tract, as between Y' elements.
        "Scer_chr03": (
            chromosome(rng, 12_000, 260, 240)
            + "N" * 200
            + chromosome(rng, 12_000, 220, 0)[:6_000]
            + revcomp(tg(rng, 120))
            + background(rng, 6_000)
        ),
        # A run of G at its end, no telomere.
        "Scer_unplaced_01": background(rng, 5_000) + "G" * 300,
    }
    path = tmp_path / "Scer.fa"
    path.write_text(
        "".join(f">{name} a description\n{seq}\n" for name, seq in records.items()),
        encoding="ascii",
    )
    return path


def test_kmers_and_revcomp():
    assert kmers("TTAGGG") == {"TTA", "TAG", "AGG", "GGG", "GGT", "GTT"}
    assert kmers("AC") == {"ACA", "CAC"}
    assert revcomp("ACCGTN") == "NACGGT"
    with pytest.raises(ValueError, match="A, C, G and T"):
        kmers("TTANGG")
    repeat = Repeat.of("ggtgtg")
    assert repeat.unit == "GGTGTG"
    assert repeat.reversed().end == repeat.start


def test_the_ends_point_outwards():
    rng = random.Random(1)
    sequence = chromosome(rng, 8_000, 300, 200)
    repeat = Repeat.of(UNIT)
    left, right = ends(sequence, repeat, cap=100)
    assert left is not None and left.start == 0 and 290 <= left.end <= 305
    assert right is not None and right.end == 8_000 and 190 <= right.length <= 205
    assert (left.strand, right.strand) == ("-", "+")
    # The other way round, the same tracts point inwards: no telomere.
    assert ends(sequence, repeat.reversed(), cap=100) == (None, None)
    # Beyond the cap, a telomere is not at the end.
    assert ends(background(rng, 300) + sequence, repeat, cap=100)[0] is None


def test_each_sequence(genome: Path):
    found, candidates = scan(genome, UNIT, cap=100, min_length=50)
    assert [c.unit for c in candidates] == [UNIT] and candidates[0].chosen
    by_name = {t.name: t for t in found}
    first = by_name["Scer_chr01"]
    assert first.ends == "both" and 25 <= first.left.start <= 30
    assert by_name["Scer_chr02"].ends == "right"
    third = by_name["Scer_chr03"]
    assert third.ends == "left"
    assert [t.strand for t in third.internal] == ["+", "-", "-"]
    assert len(third.fusions) == 1
    joined_g, joined_c = third.fusions[0]
    assert joined_g.end <= 12_000 <= 12_200 <= joined_c.start
    assert by_name["Scer_unplaced_01"].ends == "none"


def test_a_repeat_chosen_among_candidates(genome: Path):
    """A satellite at the sequences' ends points both ways, and is not chosen;
    the telomere is, turned to its G-rich strand."""
    rng = random.Random(3)
    satellite = "ATCTATTGA" * 30
    sequences = [
        ("a", satellite + chromosome(rng, 5_000, 0, 200)),
        ("b", chromosome(rng, 5_000, 250, 0) + revcomp(satellite)),
        ("c", revcomp(satellite) + chromosome(rng, 5_000, 0, 0) + satellite),
        ("d", chromosome(rng, 5_000, 210, 230)),
    ]
    assert tally(sequences, "ACACCC", "x", 100, 50).unit == "GGGTGT"
    repeat, candidates = choose(sequences, None, ["ATCTATTGA", "ACACCC"], 100, 50)
    assert repeat is not None and repeat.unit == "GGGTGT"
    assert [(c.outward, c.inward, c.chosen) for c in candidates[:2]] == [
        (2, 2, False),
        (4, 0, True),
    ]
    # The known repeats of another family are tried too: TGTGGG is ACACCC's.
    assert [(c.unit, c.source) for c in candidates[2:]] == [
        ("TTAGGG", "known"),
        ("TTTAGGG", "known"),
        ("TTAGG", "known"),
        ("GGTTACA", "known"),
    ]
    # tidk's satellite alone: budding yeast's telomere is one of the known.
    repeat, candidates = choose(sequences, None, ["ATCTATTGA"], 100, 50)
    assert repeat is not None and repeat.unit == "TGTGGG"
    assert next(c for c in candidates if c.chosen).source == "known"
    assert choose(sequences, None, [], 100, 50)[0].unit == "TGTGGG"
    # None: a run on the contigs found no repeat, none is looked for.
    assert choose(sequences, None, None, 100, 50) == (None, [])


def test_a_repeat_given_that_points_nowhere(genome: Path, caplog):
    found, candidates = scan(genome, "TTAGGG")
    assert candidates[0].chosen and candidates[0].outward == 0
    assert "TTAGGG, the telomeric repeat given" in caplog.text
    assert all(t.ends == "none" for t in found)


def test_no_repeat_found(genome: Path, caplog):
    found, candidates = scan(genome, None, None)
    assert [t.ends for t in found] == ["none"] * 4 and candidates == []
    assert "none was found on the contigs" in caplog.text
    rng = random.Random(9)
    bare = genome.parent / "bare.fa"
    bare.write_text(f">a\n{background(rng, 6_000)}\n", encoding="ascii")
    found, candidates = scan(bare, None, ["ATATATAT"])
    assert found[0].ends == "none" and not any(c.chosen for c in candidates)
    assert "no telomeric repeat found" in caplog.text


def test_read_candidates(tmp_path: Path):
    explore = tmp_path / "Scer.tidk.explore.tsv"
    explore.write_text(
        "canonical_repeat_unit\tcount\nacaccc\t20\nAATAGAT\t10\n", encoding="ascii"
    )
    assert read_candidates(explore) == (None, ["ACACCC", "AATAGAT"])
    assert read_candidates(explore, top=1) == (None, ["ACACCC"])
    own = tmp_path / "Scer.telomere_repeat.tsv"
    own.write_text(
        "repeat\tsource\toutward_ends\tinward_ends\tchosen\n"
        "AATAGAT\ttidk explore\t1\t1\tno\nGGGTGT\ttidk explore\t4\t0\tyes\n",
        encoding="ascii",
    )
    assert read_candidates(own) == ("GGGTGT", None)
    own.write_text(
        "repeat\tsource\toutward_ends\tinward_ends\tchosen\n", encoding="ascii"
    )
    assert read_candidates(own) == (None, None)


def test_the_command(genome: Path, tmp_path: Path, plain):
    outdir = tmp_path / "out"
    arguments = ["telomeres", str(genome), "-p", "Scer", "-o", str(outdir), "-r", UNIT]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    rows = [
        r.split("\t") for r in (outdir / "Scer.telomeres.tsv").read_text().splitlines()
    ]
    assert rows[0] == [
        "sequence",
        "length_bp",
        "left_bp",
        "right_bp",
        "telomeres",
        "internal",
        "fusions",
    ]
    assert [r[4] for r in rows[1:]] == ["both", "right", "left", "none"]
    assert rows[3][5:] == ["3", "1"]
    table = read_table(outdir / "Scer.telomeres.tsv")
    assert table["Scer_chr02"][0] == 15_200 and table["Scer_chr02"][1] == 0
    bed = [
        r.split("\t") for r in (outdir / "Scer.telomeres.bed").read_text().splitlines()
    ]
    assert {r[3] for r in bed} == {
        "telomere_start",
        "telomere_end",
        "telomere_fusion",
        "telomere_internal",
    }
    assert all(int(r[1]) < int(r[2]) and r[5] in "+-" for r in bed)
    repeat = (outdir / "Scer.telomere_repeat.tsv").read_text().splitlines()
    assert repeat[1].split("\t") == [UNIT, "given", "4", "1", "yes"]
    multiqc = (outdir / "Scer.telomeres_mqc.tsv").read_text()
    assert f"Scer\t{UNIT}\t4\t1\t2\t4\t1" in multiqc
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "telomeres head to head" in log
    # Again: refused without --force; the repeat the first run chose, taken.
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    again = tmp_path / "again"
    result = CliRunner().invoke(
        cli,
        ["telomeres", str(genome), "-p", "Scer", "-o", str(again), "-e", str(outdir / "Scer.telomere_repeat.tsv")],
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    assert (
        "Scer.telomere_repeat.tsv" in (again / "Scer.telomere_repeat.tsv").read_text()
    )


def test_the_command_refuses(genome: Path, tmp_path: Path, plain):
    explore = tmp_path / "explore.tsv"
    explore.write_text("canonical_repeat_unit\tcount\nACACCC\t3\n", encoding="ascii")
    both = ["telomeres", str(genome), "-p", "Scer", "-o", str(tmp_path / "o"), "-r", UNIT, "-e", str(explore)]  # fmt: skip
    result = CliRunner().invoke(cli, both)
    assert result.exit_code == 2 and "give one, or neither" in plain(result.output)
    own = tmp_path / "own"
    own.mkdir()
    table = own / "Scer.telomere_repeat.tsv"
    table.write_text(
        "repeat\tsource\toutward_ends\tinward_ends\tchosen\n", encoding="ascii"
    )
    result = CliRunner().invoke(cli, ["telomeres", str(genome), "-p", "Scer", "-o", str(own), "-e", str(table), "--force"])  # fmt: skip
    assert result.exit_code == 2 and "is one of the outputs" in plain(result.output)
    bad = ["telomeres", str(genome), "-p", "Scer", "-o", str(tmp_path / "b"), "-r", "TTAXGG"]  # fmt: skip
    result = CliRunner().invoke(cli, bad)
    assert result.exit_code == 1 and "A, C, G and T" in plain(result.output)


def test_find_skips_tracts_at_its_ends():
    rng = random.Random(5)
    sequence = chromosome(rng, 4_000, 300, 300)
    found = find(sequence, "x", Repeat.of(UNIT), 100, 50)
    assert found.ends == "both" and found.internal == [] and found.fusions == []
