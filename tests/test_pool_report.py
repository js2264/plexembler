"""`plexembler pool-report`: a pool's report, from its files and its species'."""

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.pool_report import (
    build_pool,
    library_of,
    read_sections,
    sort_pool_files,
    split_parts,
)

SPLIT_WGS = {
    "pairs": 10000,
    "kept": 9000,
    "holdout": 0,
    "duplicates": 0,
    "between_species": 0,
    "ambiguous": 500,
    "divergent": 300,
    "unmapped": 200,
    "species": {
        "Scer": {"pairs": 6000, "share": 0.6666666, "holdout": 0, "duplicates": 0},
        "Spar": {"pairs": 3000, "share": 0.3333333, "holdout": 0, "duplicates": 0},
    },
    "epsilon": 0.0123456,
}
SPLIT_HIC = {
    "pairs": 1000,
    "kept": 800,
    "holdout": 50,
    "duplicates": 0,
    "between_species": 40,
    "ambiguous": 60,
    "divergent": 30,
    "unmapped": 20,
    "species": {
        "Scer": {"pairs": 500, "share": 0.625},
        "Spar": {"pairs": 300, "share": 0.375},
    },
}
REPORT = """# plexembler report of {name}
[report]
format_version  1
sample          {name}

[genome]
length_mb    {length}
chromosomes  16
t2t          NA

[quality]
busco_complete  98.5
qv              45.2

[annotation]
genes  5800

[table: chromosomes]
name  length_bp
{name}_chr01  230000
"""


@pytest.fixture
def files(tmp_path: Path) -> list[Path]:
    def write(name: str, text: str) -> Path:
        path = tmp_path / name
        path.write_text(text, encoding="utf-8")
        return path

    return [
        write("poolA.wgs-1.split.json", json.dumps(SPLIT_WGS)),
        write("poolA.hic-1.split.json", json.dumps(SPLIT_HIC)),
        write(
            "poolA.ani_pairs.tsv",
            "species_a\tspecies_b\tani\taligned_fraction_a\taligned_fraction_b\tverdict\n"
            "Scer\tSpar\t87.50\t0.71\t0.73\tsame genus\n",
        ),
        write(
            "poolA.screen.tsv",
            "contig\tspecies\tverdict\tnew_name\treason\n"
            "Scer_c1\tScer\tkeep\tScer_c1\t\nScer_c2\tScer\tmove\tSpar_Scer_c2\tits reads\n"
            "Spar_c1\tSpar\tkeep\tSpar_c1\t\nSpar_m\tSpar\torganelle\tSpar_chrM\t\n",
        ),
        write(
            "poolA.genome.qc.species.tsv",
            "name\tqc_intra_contig_short\tqc_intra_contig_long\tqc_inter_contig_intra_genome\t"
            "qc_inter_genome\tqc_intra_genome_ratio\n"
            "Scer\t300\t20\t50\t20\t0.95\nSpar\t200\t10\t30\t20\t0.92\n",
        ),
        write(
            "poolA.genome.network.tsv",
            "node1\tnode2\tvalue\nScer\tScer\t900\nScer\tSpar\t20\nSpar\tSpar\t580\n",
        ),
        write("Scer.report.txt", REPORT.format(name="Scer", length="12.1")),
        write("Spar.report.txt", REPORT.format(name="Spar", length="11.9")),
        write(
            "Scer.ambiguous.tsv",
            "gene\tYPD_1\tGAL_1\nScer_000010\t0.000\t0.100\nScer_000020\t0.500\tNA\n"
            "Scer_000030\t0.250\t0.000\n",
        ),
        write("notes.txt", "nothing\n"),
    ]  # fmt: skip


def test_the_files_sorted(files):
    found = sort_pool_files(files, "poolA")
    assert [p.name for p in found.splits] == [
        "poolA.hic-1.split.json",
        "poolA.wgs-1.split.json",
    ]
    assert found.ani is not None and found.network is not None
    assert sorted(found.reports) == ["Scer", "Spar"]
    assert list(found.ambiguous) == ["Scer"]
    assert library_of(found.splits[0], "poolA") == "hic-1"


def test_the_parts_of_a_library():
    parts = split_parts(SPLIT_HIC, ["Scer", "Spar"])
    assert parts["Scer"] == 50.0 and parts["held out"] == 5.0
    assert parts["between species"] == 4.0
    assert sum(parts.values()) == pytest.approx(100)
    assert split_parts({"pairs": 0}, ["Scer"]) == {}


def test_a_species_report_read_back(files):
    sections = read_sections(next(f for f in files if f.name == "Scer.report.txt"))
    assert sections["genome"] == {"length_mb": "12.1", "chromosomes": "16", "t2t": None}
    assert "chromosomes" not in sections  # a table, left out


def test_the_pool(files):
    report = build_pool("poolA", files, {"wgs-1": "wgs", "hic-1": "hic"})
    assert report.sections["pool"] == {
        "species": 2,
        "libraries": 2,
        "closest_ani": 87.5,
        "hic_between_species_pct": round(100 * 20 / 1500, 2),
    }
    # The libraries, WGS first.
    libraries = report.tables["libraries"].rows
    assert [row[:3] for row in libraries] == [
        ("wgs-1", "wgs", 10000),
        ("hic-1", "hic", 1000),
    ]
    assert libraries[0][3:] == (90.0, 5.0, 0.0, 3.0, 2.0, 0.0123)
    assert libraries[1][-1] is None
    assert report.tables["species"].rows[0] == (
        "Scer",
        12.1,
        16,
        None,
        98.5,
        45.2,
        5800,
    )
    assert ("wgs-1", "Scer", 6000, 0.6667) in report.tables["shares"].rows
    assert report.tables["ani"].rows == [("Scer", "Spar", 87.5, "same genus")]
    assert report.plots["plot-ani"]["data"][0]["z"] == [[100.0, 87.5], [87.5, 100.0]]
    assert report.tables["screen"].rows == [("Scer", 1, 1, 0, 0), ("Spar", 1, 0, 0, 1)]
    assert report.tables["hic_map"].rows[0] == ("Scer", 0.95, 20)
    # A gene shares its reads at 25 % or more; NA is no gene.
    assert report.tables["shared_reads"].rows == [
        ("Scer", "YPD_1", 3, 2, round(200 / 3, 2)),
        ("Scer", "GAL_1", 2, 0, 0.0),
    ]
    assert set(report.plots) == {"plot-composition", "plot-ani", "plot-contacts"}
    contacts = report.plots["plot-contacts"]["data"][0]["z"]
    assert contacts[0][1] == round(100 * 20 / 920, 2)


def test_a_library_of_no_pairs_keeps_its_row(files, tmp_path: Path):
    """An RNA-seq library STAR aligned nothing of: its row in the plot
    empty, the others' bars on their own rows."""
    empty = tmp_path / "poolA.rna-1.split.json"
    empty.write_text(json.dumps({"pairs": 0, "species": {}}), encoding="utf-8")
    report = build_pool(
        "poolA", [empty, *files], {"wgs-1": "wgs", "hic-1": "hic", "rna-1": "rnaseq"}
    )
    plot = report.plots["plot-composition"]["data"]
    libraries = ["wgs-1", "hic-1", "rna-1"]
    for trace in plot:
        assert trace["y"] == libraries and len(trace["x"]) == len(libraries)
    scer = next(trace for trace in plot if trace["name"] == "Scer")
    assert scer["x"] == [60.0, 50.0, 0.0]
    assert report.tables["libraries"].rows[2][2:4] == (0, None)


def test_a_pool_without_its_files(tmp_path: Path):
    report = build_pool("poolA", [])
    assert report.sections["pool"] == {
        "species": 0,
        "libraries": 0,
        "closest_ani": None,
        "hic_between_species_pct": None,
    }
    assert report.plots == {}


def test_the_command(files, tmp_path: Path, plain):
    outdir = tmp_path / "pools" / "poolA"
    arguments = ["pool-report", *map(str, files), "-p", "poolA", "-o", str(outdir), "-t", "wgs-1=wgs", "-t", "hic-1=hic"]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    text = (outdir / "poolA.report.txt").read_text()
    assert "[pool]" in text and "[table: libraries]" in text
    page = (outdir / "poolA.report.html").read_text()
    assert 'href="../../species/Scer/Scer.report.html"' in page
    assert "plot-composition" in page
    mqc = (outdir / "poolA.report_mqc.yaml").read_text()
    assert "plexembler_pool_report" in mqc
    log = plain(next(outdir.glob("poolA.plexembler_*.log")).read_text())
    assert "poolA: 2 species, 2 libraries; the closest two at 87.5 % ANI" in log
    # Its outputs refused, then overwritten; another root for the species.
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    again = CliRunner().invoke(
        cli, [*arguments, "--force", "--species-root", "species"]
    )
    assert again.exit_code == 0, again.output
    assert (
        'href="species/Scer/Scer.report.html"'
        in (outdir / "poolA.report.html").read_text()
    )
    # A split that is not JSON.
    bad = tmp_path / "poolA.bad-1.split.json"
    bad.write_text("not json", encoding="utf-8")
    result = CliRunner().invoke(
        cli, ["pool-report", str(bad), "-p", "poolA", "-o", str(tmp_path / "bad")]
    )
    assert result.exit_code == 1
    result = CliRunner().invoke(
        cli, ["pool-report", str(bad), "-p", "pool_A", "-o", str(tmp_path / "bad")]
    )
    assert result.exit_code == 2
