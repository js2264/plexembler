"""`plexembler code`: Codetta's inferred genetic code, as NCBI's table."""

from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.code import disagreements, fit, read_codetta
from plexembler.genes import _TABLES

#: Table 1's amino acids, its stops unknown, as Codetta infers them.
STANDARD = _TABLES[1].replace("*", "?")
#: The CUG-Ser clade's: CTG (the 30th codon in TCAG order) a serine.
CUG_SER = STANDARD[:19] + "S" + STANDARD[20:]


def codetta_output(path: Path, inferred: str) -> Path:
    path.write_text(
        "# Analysis arguments\nalignment_prefix   genome.fa\n#\n"
        "# Final genetic code inference\n" + inferred + "\n",
        encoding="utf-8",
    )
    return path


def test_the_table_fitted():
    assert disagreements(STANDARD, 1) == []
    assert disagreements(CUG_SER, 1) == ["CTG:L>S"]
    code = fit(CUG_SER)
    assert (code.table, code.disagreements, code.verdict, code.used) == (
        12,
        [],
        "inferred",
        12,
    )
    # Tables 1 and 11 have the same amino acids: the lowest, or the one given.
    assert fit(STANDARD).table == 1
    assert fit(STANDARD, 11).table == 11 and fit(STANDARD, 11).verdict == "agrees"
    # A code given that the genome does not fit: kept, and said to differ.
    code = fit(CUG_SER, 1)
    assert (code.table, code.verdict, code.used) == (12, "differs", 1)


def test_read_codetta(tmp_path: Path):
    assert read_codetta(codetta_output(tmp_path / "out", CUG_SER.lower())) == CUG_SER
    with pytest.raises(ValueError, match="no genetic code inference"):
        read_codetta(codetta_output(tmp_path / "bad", "FFLL"))


def test_the_command(tmp_path: Path, plain):
    out = codetta_output(tmp_path / "Calb.codetta.out", CUG_SER)
    outdir = tmp_path / "out"
    arguments = ["code", str(out), "-p", "Calb", "-o", str(outdir), "-g", "1"]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    rows = (outdir / "Calb.genetic_code.tsv").read_text().splitlines()
    assert rows[0].split("\t") == [
        "species",
        "inferred",
        "table",
        "disagreements",
        "given",
        "verdict",
        "used",
    ]
    assert rows[1].split("\t")[2:] == ["12", "none", "1", "differs", "1"]
    log = next(outdir.glob("Calb.plexembler_*.log")).read_text()
    assert (
        "the genetic code given is table 1, but its genome fits table 12 (CTG:L>S)"
        in log
    )
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    bad = codetta_output(tmp_path / "bad.out", "FF")
    result = CliRunner().invoke(
        cli, ["code", str(bad), "-p", "Calb", "-o", str(tmp_path / "b")]
    )
    assert result.exit_code == 1 and "no genetic code inference" in plain(result.output)
