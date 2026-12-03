"""`plexembler expression`: a species' counts and TPM, genes by libraries."""

from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.expression import library_of, read_featurecounts

#: featureCounts' table of two genes in two libraries.
TABLE = (
    "# Program:featureCounts v2.0.6; Command:...\n"
    "Geneid\tChr\tStart\tEnd\tStrand\tLength\t"
    "split/Scer.rna-ypd-1.bam\tScer.rna-gal-1.bam\n"
    "Scer_000010\tScer_chr01\t11\t1010\t+\t1000\t100\t0\n"
    "Scer_000020\tScer_chr01\t2001\t2500\t-\t500\t100\t40\n"
)


@pytest.fixture
def counts(tmp_path: Path) -> Path:
    path = tmp_path / "Scer.featureCounts.tsv"
    path.write_text(TABLE)
    return path


def test_libraries_and_tpm(counts):
    assert library_of("a/b/Scer.rna-ypd-1.bam", "Scer") == "rna-ypd-1"
    assert library_of("other", "Scer") == "other"
    table = read_featurecounts(counts, "Scer", {"rna-ypd-1": "YPD_1"})
    assert table.libraries == ["YPD_1", "rna-gal-1"]
    tpm = table.tpm()
    # Library 1: rates 0.1 and 0.2, a third and two thirds of a million.
    assert tpm[0][0] == pytest.approx(1e6 / 3)
    assert tpm[1][0] == pytest.approx(2e6 / 3)
    # Library 2: all of it on the second gene.
    assert [row[1] for row in tpm] == [0.0, pytest.approx(1e6)]


def test_bad_tables(tmp_path: Path, counts):
    other = tmp_path / "other.tsv"
    other.write_text("gene\tcount\n")
    with pytest.raises(ValueError, match="not a featureCounts table"):
        read_featurecounts(other, "Scer", {})
    with pytest.raises(ValueError, match="named the same"):
        read_featurecounts(counts, "Scer", {"rna-ypd-1": "x", "rna-gal-1": "x"})


def test_the_command(counts, tmp_path: Path, plain):
    outdir = tmp_path / "out"
    arguments = ["expression", str(counts), "-p", "Scer", "-o", str(outdir), "-l", "rna-ypd-1=YPD_1", "-l", "rna-gal-1=GAL_1"]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    assert (outdir / "Scer.counts.tsv").read_text().splitlines() == [
        "gene\tlength_bp\tYPD_1\tGAL_1",
        "Scer_000010\t1000\t100\t0",
        "Scer_000020\t500\t100\t40",
    ]
    tpm = (outdir / "Scer.tpm.tsv").read_text().splitlines()
    assert tpm[1] == "Scer_000010\t333333.333\t0.000"
    multiqc = (outdir / "Scer.expression_mqc.tsv").read_text()
    assert "Scer_YPD_1\t200\t2\t2" in multiqc
    assert "Scer_GAL_1\t40\t1\t2" in multiqc
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    bad = CliRunner().invoke(cli, [*arguments[:-1], "nolabel", "--force"])
    assert bad.exit_code == 2
    assert "LIBRARY=LABEL" in plain(bad.output)
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    failed = CliRunner().invoke(
        cli, ["expression", str(empty), "-p", "Scer", "-o", str(outdir), "--force"]
    )
    assert failed.exit_code == 1


def salmon_folder(path: Path, gzipped: bool = False) -> Path:
    """Salmon's quantification of a pooled library: Scer's two genes and a
    Spar gene; Scer_000020 shares reads with Spar_000020, its ortholog."""
    (path / "aux_info").mkdir(parents=True)
    (path / "quant.genes.sf").write_text(
        "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
        "Scer_000010\t1000\t850\t300000\t100\n"
        "Scer_000020\t500\t350\t100000\t20\n"
        "Spar_000020\t500\t350\t600000\t130\n",
        encoding="utf-8",
    )
    classes = (
        "4\n4\n"
        "Scer_000010-T1\nScer_000010-T2\nScer_000020-T1\nSpar_000020-T1\n"
        "2 0 1 90\n"  # Scer_000010's own
        "1 2 15\n"  # Scer_000020's own
        "2 2 3 10\n"  # shared with Spar_000020
        "1 3 125\n"
    )
    if gzipped:
        import gzip

        with gzip.open(path / "aux_info" / "eq_classes.txt.gz", "wt") as sink:
            sink.write(classes)
    else:
        (path / "aux_info" / "eq_classes.txt").write_text(classes, encoding="utf-8")
    return path


def test_salmon_tpm_and_reads_shared(tmp_path: Path):
    from plexembler.expression import (
        gene_of,
        read_ambiguous,
        read_salmon_tpm,
        species_of,
    )

    assert gene_of("Scer_000010-T2") == "Scer_000010"
    assert gene_of("Scer_000010") == "Scer_000010"
    assert species_of("Scer_000010-T2") == "Scer"
    folder = salmon_folder(tmp_path / "ypd")
    tpm = read_salmon_tpm(folder, "Scer")
    # Scer's genes alone, renormalised: 300,000 and 100,000 of 400,000.
    assert tpm == {
        "Scer_000010": pytest.approx(750_000),
        "Scer_000020": pytest.approx(250_000),
    }
    shares = read_ambiguous(folder, "Scer")
    assert shares == {"Scer_000010": 0.0, "Scer_000020": pytest.approx(10 / 25)}
    assert (
        read_ambiguous(salmon_folder(tmp_path / "gz", gzipped=True), "Scer") == shares
    )
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "quant.genes.sf").write_text("gene\tcount\n", encoding="utf-8")
    with pytest.raises(ValueError, match=r"not Salmon's quant\.genes\.sf"):
        read_salmon_tpm(bad, "Scer")


def test_the_command_with_salmon(counts, tmp_path: Path, plain):
    folder = salmon_folder(tmp_path / "salmon_ypd")
    outdir = tmp_path / "out"
    arguments = ["expression", str(counts), "-p", "Scer", "-o", str(outdir), "-l", "rna-ypd-1=YPD_1", "-s", f"rna-ypd-1={folder}"]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    tpm = (outdir / "Scer.tpm.tsv").read_text().splitlines()
    # YPD_1's, Salmon's; rna-gal-1, without Salmon, the counts'.
    assert tpm[1].split("\t") == ["Scer_000010", "750000.000", "0.000"]
    assert tpm[2].split("\t") == ["Scer_000020", "250000.000", "1000000.000"]
    assert (outdir / "Scer.ambiguous.tsv").read_text().splitlines() == [
        "gene\tYPD_1\trna-gal-1",
        "Scer_000010\t0.000\tNA",
        "Scer_000020\t0.400\tNA",
    ]
    # A library none of its pairs are in: no column of the counts, and its
    # Salmon's left out.
    unknown = CliRunner().invoke(
        cli, [*arguments[:-1], f"rna-heat-1={folder}", "--force"]
    )
    assert unknown.exit_code == 0, unknown.output
    log = plain(sorted(outdir.glob("Scer.plexembler_*.log"))[-1].read_text())
    assert "Scer: none of its pairs in rna-heat-1, Salmon's TPM of it left out" in log
    assert (outdir / "Scer.tpm.tsv").read_text().splitlines()[0] == (
        "gene\tYPD_1\trna-gal-1"
    )
