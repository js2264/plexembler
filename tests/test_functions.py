"""`plexembler functions`: each gene's functions, eggNOG-mapper's and InterProScan's."""

from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.functions import annotate, gene_of

EGGNOG = """\
## emapper-2.1.12
#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs
Scer_000010-T1\t4932.YAL001C\t0\t900\tKOG1\tFungi\tKJ\tcytochrome c oxidase\tCOX1\tGO:0004129,GO:0005739\t7.1.1.9\tko:K02256\t-\t-\t-\t-\t-\t-\t-\t-\tCOX1
Scer_000020-T1\t4932.YAL002W\t1e-50\t200\tKOG2\tFungi\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-
## 2 queries scanned
"""

INTERPROSCAN = (
    "Scer_000010-T1\tabc\t500\tPfam\tPF00115\tCOX1\t10\t400\t1e-80\tT\t01-12-2026\tIPR000883\tCytochrome c oxidase subunit I\tGO:0004129(InterPro)|GO:0009060(PANTHER)\t-\n"
    "Scer_000030-T2\tdef\t120\tSMART\tSM00001\tsomething\t1\t100\t1e-5\tT\t01-12-2026\tIPR000001\tKringle\t-\t-\n"
    "short\tline\n"
)


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_gene_of():
    assert gene_of("Scer_000010-T1") == "Scer_000010"
    assert gene_of("odd") == "odd"


def test_both_tables(tmp_path: Path):
    eggnog = write(tmp_path / "e.tsv", EGGNOG)
    interpro = write(tmp_path / "i.tsv", INTERPROSCAN)
    found = annotate(tmp_path, "Scer", eggnog, interpro)
    assert found["Scer_000010"].go == {"GO:0004129", "GO:0005739", "GO:0009060"}
    assert found["Scer_000010"].pfam == {"COX1", "PF00115"}
    rows = [
        r.split("\t")
        for r in (tmp_path / "Scer.functions.tsv").read_text().splitlines()
    ]
    assert rows[0] == [
        "gene",
        "name",
        "description",
        "cog",
        "go",
        "ec",
        "kegg_ko",
        "pfam",
        "interpro",
    ]
    assert rows[1] == [
        "Scer_000010", "COX1", "cytochrome c oxidase", "J,K",
        "GO:0004129,GO:0005739,GO:0009060", "7.1.1.9", "K02256", "COX1,PF00115", "IPR000883",
    ]  # fmt: skip
    assert rows[2] == ["Scer_000020"] + ["NA"] * 8
    assert rows[3][:3] == ["Scer_000030", "NA", "Kringle"] and rows[3][8] == "IPR000001"


def test_neither_table_or_a_bad_one(tmp_path: Path):
    with pytest.raises(ValueError, match="nothing to read"):
        annotate(tmp_path, "Scer")
    bad = write(tmp_path / "bad.tsv", "Scer_000010-T1\tx\n")
    with pytest.raises(ValueError, match="no #query header"):
        annotate(tmp_path, "Scer", eggnog=bad)


def test_the_command(tmp_path: Path, plain):
    eggnog = write(tmp_path / "e.tsv", EGGNOG)
    outdir = tmp_path / "out"
    arguments = ["functions", "-e", str(eggnog), "-p", "Scer", "-o", str(outdir)]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    assert (outdir / "Scer.functions.tsv").exists()
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "2 genes with a function: 2 proteins of eggNOG-mapper's, 0 matches" in log
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    result = CliRunner().invoke(
        cli, ["functions", "-p", "Scer", "-o", str(tmp_path / "n")]
    )
    assert result.exit_code == 1 and "nothing to read" in plain(result.output)
