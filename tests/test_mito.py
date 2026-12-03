"""`plexembler mito`: MFannot's mitochondrial genes, as GFF3 and a table."""

from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.mito import genes, kind_of, read_masterfile

#: A masterfile as MFannot writes one: each sequence line its first base's
#: position; a forward tRNA, with an anticodon marked ``!``; a reverse gene;
#: a gene of two exons, its intron holding an ORF.
MASTERFILE = """\
>Scer_chrM
;; Masterfile modified automatically by mfannot
     1  AAAAAAAAAA
;     G-trnA(ugc) ==> start
    11  GGG!TGC!GGGG
;     G-trnA(ugc) ==> end
    21  TTTTTTTTTT
;     G-atp9 <== end
    31  CCCCCCCCCCCCCCCCCCCC
;     G-atp9 <== start
    51  AAAAAAAAAA
;     G-cox1 ==> start
;     G-cox1-E1 ==> start
    61  ATGATGATGA
;     G-cox1-E1 ==> end
;     G-cox1-I1 ==> start
    71  GTAAGTAAGT
;     G-cox1-I1-orf100 ==> start
    81  ATGCCCCCCC
;     G-cox1-I1-orf100 ==> end
    91  AAAAAAAAAG
;     G-cox1-I1 ==> end
;     G-cox1-E2 ==> start
   101  TTTTTTTTAA
;     G-cox1-E2 ==> end
;     G-cox1 ==> end
   111  AAAAA
"""


@pytest.fixture
def masterfile(tmp_path: Path) -> Path:
    path = tmp_path / "Scer_chrM.fa.new"
    path.write_text(MASTERFILE, encoding="utf-8")
    return path


def test_kinds():
    assert [kind_of(n) for n in ("trnA(ugc)", "rns", "rnpB", "cox1", "orf100")] == [
        "tRNA", "rRNA", "ncRNA", "protein", "protein"
    ]  # fmt: skip


def test_the_features_and_genes(masterfile: Path):
    sequence, features = read_masterfile(masterfile)
    assert sequence == "Scer_chrM"
    places = {f.name: (f.start, f.end, f.strand) for f in features}
    assert places["trnA(ugc)"] == (11, 20, "+")
    assert places["atp9"] == (31, 50, "-")
    assert places["cox1"] == (61, 110, "+")
    found = {g.name: g for g in genes(features)}
    assert set(found) == {"trnA(ugc)", "atp9", "cox1", "cox1-I1-orf100"}
    assert found["cox1"].exons == [(61, 70), (101, 110)]
    assert found["atp9"].exons == [(31, 50)]


def test_a_feature_without_its_end(tmp_path: Path):
    bad = tmp_path / "bad.new"
    bad.write_text(">m\n;     G-cox2 ==> start\n     1  ATG\n", encoding="utf-8")
    with pytest.raises(ValueError, match="without an end: cox2"):
        read_masterfile(bad)
    empty = tmp_path / "empty.new"
    empty.write_text("     1  ATG\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no sequence"):
        read_masterfile(empty)


def test_the_command(masterfile: Path, tmp_path: Path, plain):
    outdir = tmp_path / "out"
    arguments = ["mito", str(masterfile), "-p", "Scer", "-o", str(outdir)]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    gff3 = (outdir / "Scer.mito.gff3").read_text().splitlines()
    assert gff3[0] == "##gff-version 3"
    cds = [line.split("\t") for line in gff3 if "\tCDS\t" in line]
    assert [(c[3], c[4], c[6], c[8]) for c in cds if "cox1." in c[8]] == [
        ("61", "70", "+", "ID=Scer_mt_cox1.1;Parent=Scer_mt_cox1"),
        ("101", "110", "+", "ID=Scer_mt_cox1.2;Parent=Scer_mt_cox1"),
    ]
    assert any("\ttRNA\t11\t20\t" in line for line in gff3)
    table = (outdir / "Scer.mito.tsv").read_text().splitlines()
    assert table[0].split("\t") == [
        "gene",
        "name",
        "kind",
        "sequence",
        "start",
        "end",
        "strand",
        "exons",
    ]
    assert "Scer_mt_atp9\tatp9\tprotein\tScer_chrM\t31\t50\t-\t1" in table
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "4 genes on Scer_chrM: 3 proteins, 0 rRNAs, 1 tRNAs" in log
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    bad = tmp_path / "bad.new"
    bad.write_text("     1  ATG\n", encoding="utf-8")
    result = CliRunner().invoke(
        cli, ["mito", str(bad), "-p", "Scer", "-o", str(tmp_path / "b")]
    )
    assert result.exit_code == 1 and "no sequence" in plain(result.output)
