"""`plexembler agp`: a scaffolder's layout as an AGP, checked against the contigs."""

import gzip
from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.agp import (
    Part,
    Scaffold,
    check,
    is_info_frags,
    lay_out,
    read_agp,
    read_fasta,
    read_info_frags,
    sequence_of,
    write_outputs,
)
from plexembler.cli import cli

#: Three contigs; ctg2 to be laid reversed, ctg3's end left out.
CONTIGS = {
    "ctg1": "ACGTACGTAA" * 10,
    "ctg2": "GGGCCCAATT" * 6,
    "ctg3": "TTTTGGGGCC" * 5,
}

#: instaGRAAL's layout: ctg1 in three fragments, then ctg2 reversed in two;
#: ctg3's first 30 bases alone.
INFO_FRAGS = """>new_scaffold_1
init_contig\tid_frag\torientation\tstart\tend
ctg1\t1\t1\t0\t40
ctg1\t2\t1\t40\t70
ctg1\t3\t1\t70\t100
ctg2\t5\t-1\t30\t60
ctg2\t4\t-1\t0\t30
>new_scaffold_2
init_contig\tid_frag\torientation\tstart\tend
ctg3\t1\t1\t0\t30
"""


def write_contigs(path: Path) -> Path:
    path.write_text(
        "".join(f">{n} extra words\n{s}\n" for n, s in CONTIGS.items()),
        encoding="ascii",
    )
    return path


def test_instagraal_fragments_merged(tmp_path: Path):
    layout = tmp_path / "info_frags.txt"
    layout.write_text(INFO_FRAGS, encoding="ascii")
    assert is_info_frags(layout)
    scaffolds = read_info_frags(layout, gap=100)
    assert [s.name for s in scaffolds] == ["new_scaffold_1", "new_scaffold_2"]
    first = scaffolds[0]
    assert first.parts == [Part("ctg1", 0, 100, "+"), Part("ctg2", 0, 60, "-")]
    assert first.gaps == [100, 0]
    assert first.length == 260


def test_the_layout_checked_and_its_left_out_parts_kept(tmp_path: Path):
    layout = tmp_path / "info_frags.txt"
    layout.write_text(INFO_FRAGS, encoding="ascii")
    scaffolds, contigs = lay_out(layout, write_contigs(tmp_path / "contigs.fa"), 100)
    assert [s.name for s in scaffolds] == [
        "new_scaffold_1",
        "new_scaffold_2",
        "unplaced_1",
    ]
    assert scaffolds[-1].parts == [Part("ctg3", 30, 50, "+")]
    write_outputs(scaffolds, contigs, tmp_path / "out", "Scer")
    agp = (tmp_path / "out" / "Scer.agp").read_text().splitlines()
    assert agp[0] == "##agp-version\t2.1"
    assert agp[1].split("\t") == [
        "new_scaffold_1",
        "1",
        "100",
        "1",
        "W",
        "ctg1",
        "1",
        "100",
        "+",
    ]
    assert agp[2].split("\t")[4:] == [
        "N",
        "100",
        "scaffold",
        "yes",
        "proximity_ligation",
    ]
    assert agp[3].split("\t") == [
        "new_scaffold_1",
        "201",
        "260",
        "3",
        "W",
        "ctg2",
        "1",
        "60",
        "-",
    ]
    with gzip.open(tmp_path / "out" / "Scer.fa.gz", "rt") as handle:
        written = {}
        name = ""
        for line in handle:
            if line.startswith(">"):
                name = line[1:].strip()
                written[name] = ""
            else:
                written[name] += line.strip()
    reversed_ctg2 = CONTIGS["ctg2"].translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert written["new_scaffold_1"] == CONTIGS["ctg1"] + "N" * 100 + reversed_ctg2
    assert written["unplaced_1"] == CONTIGS["ctg3"][30:]
    # The AGP written reads back the same.
    again = read_agp(tmp_path / "out" / "Scer.agp")
    assert [(s.name, s.parts, s.gaps) for s in again] == [
        (s.name, s.parts, s.gaps) for s in scaffolds
    ]


def test_an_agp_laid_out(tmp_path: Path):
    agp = tmp_path / "yahs.agp"
    agp.write_text(
        "scaffold_1\t1\t100\t1\tW\tctg1\t1\t100\t+\n"
        "scaffold_1\t101\t200\t2\tN\t100\tscaffold\tyes\tproximity_ligation\n"
        "scaffold_1\t201\t260\t3\tW\tctg2\t1\t60\t-\n"
        "scaffold_2\t1\t50\t1\tW\tctg3\t1\t50\t+\n",
        encoding="ascii",
    )
    assert not is_info_frags(agp)
    scaffolds, _ = lay_out(agp, write_contigs(tmp_path / "contigs.fa"), 100)
    assert [s.name for s in scaffolds] == ["scaffold_1", "scaffold_2"]


@pytest.mark.parametrize(
    ("lines", "message"),
    [
        ("scaffold_1\t1\t100\t1\tW\tctg9\t1\t100\t+\n", "not one of the contigs"),
        ("scaffold_1\t1\t120\t1\tW\tctg1\t1\t120\t+\n", "past the contig's end"),
        (
            "scaffold_1\t1\t100\t1\tW\tctg1\t1\t100\t+\nscaffold_2\t1\t20\t1\tW\tctg1\t81\t100\t+\n",
            "overlaps another part",
        ),
    ],
)
def test_a_layout_the_contigs_refute(tmp_path: Path, lines: str, message: str):
    agp = tmp_path / "bad.agp"
    agp.write_text(lines, encoding="ascii")
    with pytest.raises(ValueError, match=message):
        lay_out(agp, write_contigs(tmp_path / "contigs.fa"), 100)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("scaffold_1\t1\t100\t1\tW\n", "5 columns"),
        ("scaffold_1\t5\t100\t1\tW\tctg1\t1\t96\t+\n", "from 5 to 100, after 0"),
        ("scaffold_1\t1\t100\t1\tW\tctg1\t1\t90\t+\n", "90 bases long"),
        (
            "scaffold_1\t1\t100\t1\tN\t100\tscaffold\tyes\tproximity_ligation\n",
            "starts with a gap",
        ),
        ("scaffold_1\t1\t100\t1\tW\tctg1\t1\t100\t?\n", "an orientation of ?"),
    ],
)
def test_a_malformed_agp(tmp_path: Path, text: str, message: str):
    agp = tmp_path / "bad.agp"
    agp.write_text(text, encoding="ascii")
    with pytest.raises(ValueError, match=message):
        read_agp(agp)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("ctg1\t1\t1\t0\t40\n", "not instaGRAAL's"),
        (">s\nctg1\t1\t2\t0\t40\n", "an orientation of 2"),
        (">s\nctg1\t1\t1\t40\t40\n", "ending at its start"),
    ],
)
def test_malformed_info_frags(tmp_path: Path, text: str, message: str):
    layout = tmp_path / "info_frags.txt"
    layout.write_text(text, encoding="ascii")
    with pytest.raises(ValueError, match=message):
        read_info_frags(layout, 100)


def test_the_contigs_read(tmp_path: Path):
    fasta = write_contigs(tmp_path / "contigs.fa")
    assert read_fasta(fasta) == CONTIGS
    two = tmp_path / "two.fa"
    two.write_text(">a\nACGT\n>a\nACGT\n", encoding="ascii")
    with pytest.raises(ValueError, match="two sequences named a"):
        read_fasta(two)
    empty = tmp_path / "empty.fa"
    empty.write_text("", encoding="ascii")
    with pytest.raises(ValueError, match="no sequence"):
        read_fasta(empty)
    text = tmp_path / "text.fa"
    text.write_text("ACGT\n", encoding="ascii")
    with pytest.raises(ValueError, match="not a FASTA"):
        read_fasta(text)
    assert sequence_of(Part("ctg2", 0, 3, "-"), {"ctg2": "GGA"}) == "TCC"
    assert check([Scaffold("s", [Part("ctg2", 0, 3)], [0])], {"ctg2": "GGA"}) == []


def test_the_command(tmp_path: Path, plain):
    layout = tmp_path / "info_frags.txt"
    layout.write_text(INFO_FRAGS, encoding="ascii")
    contigs = write_contigs(tmp_path / "contigs.fa")
    outdir = tmp_path / "out"
    arguments = [
        "agp",
        str(layout),
        "-c",
        str(contigs),
        "-p",
        "Scer",
        "-o",
        str(outdir),
    ]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    assert (outdir / "Scer.agp").exists() and (outdir / "Scer.fa.gz").exists()
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "2 scaffolds, 290 bases (gaps included), from 3 contigs" in log
    assert "1 parts of the contigs left out of the layout, 20 bases" in log
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    empty = tmp_path / "empty.txt"
    empty.write_text(">nothing\n", encoding="ascii")
    result = CliRunner().invoke(
        cli,
        [
            "agp",
            str(empty),
            "-c",
            str(contigs),
            "-p",
            "Scer",
            "-o",
            str(tmp_path / "e"),
        ],
    )
    assert result.exit_code == 1
    assert "no scaffold" in plain(result.output)
