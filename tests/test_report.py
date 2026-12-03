"""`plexembler report`: a species' report, from the files the pipeline wrote."""

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.report import build, sort_files

BUSCO = "\tC:95.5%[S:94.0%,D:1.5%],F:2.0%,M:2.5%,n:2137\n"


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture
def files(tmp_path: Path) -> list[Path]:
    return [
        write(
            tmp_path / "Scer.assembly.selection.tsv",
            "candidate\tkept\tbusco_complete\tbusco_single\tbusco_duplicated\tbusco_fragmented\t"
            "busco_missing\tbusco_n\tqv\tcontigs\tcontig_n50\ttotal_length\treason\n"
            "flye\tyes\t95.5\t94.0\t1.5\t2.0\t2.5\t2137\t45.2\t18\t800000\t12000000\tthe highest QV\n"
            "hifiasm\tno\t95.0\t93.0\t2.0\t2.0\t3.0\t2137\tinf\t25\t600000\t12100000\t\n",
        ),
        write(
            tmp_path / "Scer.polish.selection.tsv",
            "candidate\tkept\tqv\treason\ndraft\tno\t40.0\t\npypolca\tyes\t48.1\tthe highest QV\n",
        ),
        write(
            tmp_path / "poolA.poolA-wgs.split.tsv",
            "species\tpairs\tshare\tholdout\tduplicates\nScer\t9000\t0.6000\t1000\t0\nCgla\t6000\t0.4000\t600\t0\n",
        ),
        write(
            tmp_path / "poolA.screen.tsv",
            "contig\tspecies\tverdict\tnew_name\n"
            "Scer_c1\tScer\tkeep\tScer_c1\nScer_c2\tScer\tmove\tCgla_Scer_c2\nScer_m\tScer\torganelle\tScer_chrM\n"
            "Cgla_c1\tCgla\tkeep\tCgla_c1\n",
        ),
        write(
            tmp_path / "Scer.names.tsv",
            "name\toriginal_name\tlength_bp\trole\n"
            "Scer_chr01\tscaffold_1\t1500000\tchromosome\nScer_chr02\tscaffold_2\t1000000\tchromosome\n"
            "Scer_chrM\tscaffold_3\t85000\torganelle\nScer_unplaced_01\tscaffold_4\t15000\tunplaced\n",
        ),
        write(tmp_path / "short_summary.specific.saccharomycetes_odb12.Scer.fa.txt", BUSCO),
        write(tmp_path / "Scer.genome.wgs.qv", "Scer.fa\t100\t12000000\t48.12\t1.5e-05\n"),
        write(
            tmp_path / "Scer.junctions.tsv",
            "scaffold\tposition\tleft_contig\tright_contig\tobserved\texpected\tratio\tverdict\n"
            "Scer_chr01\t700000\ta\tb\t500\t480.0\t1.042\tsupported\n",
        ),
        write(
            tmp_path / "Scer.genes.tsv",
            "gene\ttranscripts\tchromosome\tstart\tend\tstrand\texons\tprotein_length\toriginal_name\n"
            "Scer_000010\t1\tScer_chr01\t11\t1010\t+\t2\t300\tg1\nScer_000020\t2\tScer_chr01\t2001\t2500\t-\t1\t150\tg2\n",
        ),
        write(tmp_path / "short_summary.specific.saccharomycetes_odb12.Scer.proteins.faa.txt", BUSCO.replace("95.5", "93.0")),
        write(tmp_path / "Scer.counts.tsv", "gene\tlength_bp\tYPD_1\tGAL_1\nScer_000010\t1000\t10\t20\nScer_000020\t500\t5\t0\n"),
        write(
            tmp_path / "Scer.telomeres.tsv",
            "sequence\tlength_bp\tleft_bp\tright_bp\ttelomeres\tinternal\tfusions\n"
            "Scer_chr01\t1500000\t310\t280\tboth\t2\t0\nScer_chr02\t1000000\t0\t300\tright\t1\t1\n"
            "Scer_chrM\t85000\t0\t0\tnone\t0\t0\nScer_unplaced_01\t15000\t0\t0\tnone\t0\t0\n",
        ),
        write(
            tmp_path / "Scer.centromeres.tsv",
            "sequence\tlength_bp\tstart\tend\tposition\tresolution_bp\tagree\tenrichment\t"
            "second_peak\tsecond_position\tverdict\n"
            "Scer_chr01\t1500000\t140000\t170000\t155000\t10000\t1.00\t6.10\t0.12\t900000\tcentromere\n"
            "Scer_chr02\t1000000\t400000\t430000\t415000\t10000\t0.00\t1.40\t0.30\t100000\tuncertain\n",
        ),
        write(
            tmp_path / "Scer.ploidy.json",
            json.dumps(
                {
                    "species": "Scer", "declared": 2, "ploidy": 2,
                    "balance": {
                        "ont": {"sites": 900, "per_kb": 0.6, "ploidy": 2, "fits": {}},
                        "wgs-1": {"sites": 1200, "per_kb": 0.8, "ploidy": 2, "fits": {}},
                        "wgs-2": {"sites": 1300, "per_kb": 0.85, "ploidy": 3, "fits": {}},
                    },
                    "smudgeplot": {"smudge": "AB", "ploidy": 2, "share": 0.9},
                    "depth": {"ont": {"median": 40.0}},
                    "aneuploid": [
                        {"sequence": "Scer_chr02", "call": "gain", "copies": {"ont": 3.1}}
                    ],
                    "organelles": {"Scer_chrM": {"ont": 52.0, "wgs-1": 61.5}},
                }
            ),
        ),
        write(
            tmp_path / "Scer.scaffold.selection.tsv",
            "candidate\tkept\tsequences\tchromosomes\tlong_scaffolds\tn_chromosomes\tt2t\tjoins\t"
            "unsupported_joins\tthin_joins\tscaffold_n50\ttotal_length\treason\n"
            "yahs\tno\t3\t2\t1\t2\t0\t1\t0\t1\t2500000\t2600000\t\n"
            "contigs\tyes\t4\t2\t2\t2\t1\t0\t0\t0\t1500000\t2600000\tits scaffolds of 100000 bases or more nearest n_chromosomes (2)\n",
        ),
        write(tmp_path / "unknown.txt", "nothing\n"),
    ]  # fmt: skip


def test_files_sorted(files):
    found = sort_files(files, "Scer")
    assert found.busco.name.endswith("Scer.fa.txt")
    assert found.proteins_busco.name.endswith("Scer.proteins.faa.txt")
    assert found.qv.name == "Scer.genome.wgs.qv"
    assert [p.name for p in found.splits] == ["poolA.poolA-wgs.split.tsv"]


def test_the_report(files):
    report = build("Scer", "poolA", files)
    assert report.sections["assembly"]["kept"] == "flye"
    assert report.sections["polishing"]["qv"] == 48.1
    assert report.sections["screen"] == {
        "keep": 1,
        "move": 1,
        "drop": 0,
        "organelle": 1,
    }
    assert report.sections["genome"]["chromosomes"] == 2
    assert report.sections["genome"]["t2t"] == 1
    assert report.sections["telomeres"] == {
        "both_ends": 1,
        "one_end": 1,
        "internal": 3,
        "ends_joined": 1,
    }
    assert report.tables["chromosomes"].rows[0][4:] == (310, 280, 2, 155000, None)
    # An uncertain centromere is no centromere in the karyotype.
    assert report.tables["chromosomes"].rows[1][4:] == (0, 300, 1, None, None)
    assert report.sections["centromeres"] == {
        "found": 1,
        "searched": 2,
        "dicentric": 0,
        "uncertain": 1,
        "resolution_bp": 10000,
    }
    # The WGS libraries' likeliest ploidy, the most heterozygous of them, and
    # the mitochondrion's copies by WGS depth.
    assert report.sections["ploidy"] == {
        "declared": 2,
        "counted_as": 2,
        "nanopore": 2,
        "wgs": 2,
        "smudgeplot": 2,
        "heterozygous_per_kb_nanopore": 0.6,
        "heterozygous_per_kb_wgs": 0.85,
        "aneuploid": 1,
        "aneuploid_chromosomes": "Scer_chr02 (gain)",
        "mitochondrion_copies": 61.5,
    }
    assert report.sections["scaffold"] == {
        "candidates": 2,
        "kept": "contigs",
        "reason": "its scaffolds of 100000 bases or more nearest n_chromosomes (2)",
        "long_scaffolds": 2,
        "n_chromosomes": 2,
        "t2t_supported": 1,
    }
    assert report.tables["scaffold_candidates"].rows[0] == (
        "yahs",
        "no",
        1,
        0,
        1,
        1,
        2500000,
    )
    assert report.sections["genome"]["length_mb"] == 2.6
    assert report.sections["quality"]["busco_complete"] == 95.5
    assert report.sections["quality"]["qv"] == 48.12
    assert report.sections["scaffolding"]["supported"] == 1
    assert report.sections["annotation"] == {
        "genes": 2,
        "proteins_busco_complete": 93.0,
        "transcripts": 3,
        "genes_with_introns": 1,
        # Steps behind a database that did not run.
        "genetic_code": None,
        "omark_single": None,
        "omark_consistent": None,
        "genes_with_function": None,
    }
    assert report.sections["expression"] == {"libraries": 2, "pairs_on_genes": 35}
    assert report.tables["libraries"].rows == [("poolA-wgs", 9000, 0.6)]
    # An infinite QV is written as missing.
    assert report.tables["candidates"].rows[1][3] is None


def test_no_centromere_found(tmp_path: Path, files):
    names = next(f for f in files if f.name == "Scer.names.tsv")
    table = tmp_path / "none" / "Scer.centromeres.tsv"
    table.parent.mkdir()
    table.write_text(
        "sequence\tlength_bp\tstart\tend\tposition\tresolution_bp\tagree\t"
        "enrichment\tsecond_peak\tsecond_position\tverdict\n"
        "Scer_chr01\t1500000\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tnone\n"
        "Scer_chr02\t1000000\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tnone\n",
        encoding="ascii",
    )
    report = build("Scer", None, [names, table])
    assert report.sections["centromeres"] == {
        "found": 0,
        "searched": 2,
        "dicentric": 0,
        "uncertain": 0,
        "resolution_bp": None,
    }
    assert {row[-1] for row in report.tables["chromosomes"].rows} == {None}


def test_a_species_with_its_genome_alone(tmp_path: Path, files):
    names = next(f for f in files if f.name == "Scer.names.tsv")
    report = build("Scer", None, [names])
    assert report.sections["quality"] == {"busco_complete": None, "qv": None}
    assert report.sections["genome"]["t2t"] is None
    assert "telomeres" not in report.sections
    assert report.tables["chromosomes"].rows[0][4:] == (None,) * 5
    assert "centromeres" not in report.sections
    assert "ploidy" not in report.sections
    assert "expression" not in report.sections


def test_the_command(files, tmp_path: Path):
    outdir = tmp_path / "out"
    arguments = [
        "report",
        *map(str, files),
        "-p",
        "Scer",
        "--pool",
        "poolA",
        "-o",
        str(outdir),
    ]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    text = (outdir / "Scer.report.txt").read_text()
    assert "[genome]" in text and "chromosomes" in text
    assert "plexembler_report" in (outdir / "Scer.report_mqc.yaml").read_text()
    assert "<html" in (outdir / "Scer.report.html").read_text().lower()
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "2600000 bases in 2 chromosomes; BUSCO 95.5 %, QV 48.12" in log
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    bad = tmp_path / "Scer.genes.tsv"
    bad.write_text("gene\n1\n")
    failed = CliRunner().invoke(
        cli, ["report", str(bad), "-p", "Scer", "-o", str(outdir), "--force"]
    )
    assert failed.exit_code == 1


CLOSEST = (
    "rank\taccession\tname\tani\tspecies_containment\tmatch_containment\tshared_bp\tlineage\tsequence\n"
    "1\tGCA_000146045.2\tGCA_000146045.2 Saccharomyces cerevisiae S288C\t99.30\t80.45\t23.81\t2712000\tEukaryota;Saccharomyces\tdownloaded\n"
    "2\tNA\tmy own yeast\t91.00\t30.00\t10.00\t1200000\tNA\tNA\n"
)
DOTPLOT = (
    "genome\tsequence\tlabel\tlength_bp\taligned_bp\taligned_fraction\tidentity\tbest_match\tbest_match_share\tstrand\n"
    "species\tScer_chr01\tchr01\t1500000\t1500000\t100.00\t99.00\tBK006938.2\t100.00\t+\n"
    "species\tScer_chr02\tchr02\t1000000\t500000\t50.00\t97.00\tBK006936.2\t100.00\t-\n"
    "species\tScer_unplaced_01\tunplaced_01\t15000\t0\t0.00\tNA\tNA\tNA\tNA\n"
    "reference\tBK006938.2\tchrIV\t1531933\t1500000\t97.92\t99.00\tScer_chr01\t100.00\t+\n"
)
FIGURE = {
    "data": [{"type": "scatter", "x": [0, 1, None], "y": [0, 1, None]}],
    "layout": {},
}


def test_the_closest_genome_and_its_dotplot(tmp_path: Path, files):
    import json

    extra = [
        write(tmp_path / "Scer.closest.tsv", CLOSEST),
        write(tmp_path / "Scer.dotplot.tsv", DOTPLOT),
        write(tmp_path / "Scer.dotplot.json", json.dumps(FIGURE)),
    ]
    found = sort_files(files + extra, "Scer")
    assert found.closest.name == "Scer.closest.tsv"
    assert found.dotplot.name == "Scer.dotplot.tsv"
    assert found.dotplot_figure.name == "Scer.dotplot.json"

    report = build("Scer", "poolA", files + extra)
    section = report.sections["closest_genome"]
    assert section["matches"] == 2
    assert section["accession"] == "GCA_000146045.2"
    assert section["name"] == "Saccharomyces cerevisiae S288C"
    assert section["ani"] == 99.3
    assert section["lineage"] == "Eukaryota;Saccharomyces"
    assert section["sequence"] == "downloaded"
    assert section["species_aligned"] == round(100 * 2000000 / 2515000, 2)
    assert section["reference_aligned"] == 97.92
    # The species' identity, its sequences weighed by their aligned bases.
    assert section["identity"] == round((1500000 * 99 + 500000 * 97) / 2000000, 2)
    assert report.tables["closest_genomes"].rows[1][:3] == (2, "NA", "my own yeast")
    assert report.tables["alignment_to_closest"].rows[1][4:6] == (50.0, 97.0)
    assert report.plots["plot-dotplot"] == FIGURE

    outdir = tmp_path / "out"
    arguments = ["report", *map(str, files + extra), "-p", "Scer", "-o", str(outdir)]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    text = (outdir / "Scer.report.txt").read_text()
    assert "[closest_genome]" in text
    assert "[table: alignment_to_closest]" in text
    assert "plot-dotplot" in (outdir / "Scer.report.html").read_text()


def test_a_species_without_a_closest_genome(tmp_path: Path):
    header = CLOSEST.splitlines()[0] + "\n"
    report = build("Scer", None, [write(tmp_path / "Scer.closest.tsv", header)])
    section = report.sections["closest_genome"]
    assert section["matches"] == 0
    assert section["accession"] is None and section["sequence"] is None
    assert section["species_aligned"] is None
    assert report.tables["closest_genomes"].rows == []
    assert report.plots == {}


OMARK = """#The selected clade was Saccharomycetaceae
#Number of conserved HOGs is: 4012
#Results on conserved HOGs is:
#S:Single:S, D:Duplicated[U:Unexpected,E:Expected],M:Missing
3825\t91\t30\t61\t96
#S:95.34%,D:2.27%[U:0.75%,E:1.52%],M:2.39%
#On the whole proteome, there are 5806 proteins
#Of which:
#A:Consistent (taxonomically)[P:Partial hits,F:Fragmented], I: Inconsistent
5302\t188\t83\t104\t14\t16\t0\t0\t0\t390
#A:91.32%[P:3.24%,F:1.43%],I:1.79%[P:0.24%,F:0.28%],C:0.00%[P:0.00%,F:0.00%],U:6.72%
"""


def test_the_annotation_its_code_checks_functions_and_mitochondrion(tmp_path: Path):
    files = [
        write(
            tmp_path / "Scer.genetic_code.tsv",
            "species\tinferred\ttable\tdisagreements\tgiven\tverdict\tused\n"
            f"Scer\t{'?' * 64}\t1\tnone\tNA\tinferred\t1\n",
        ),
        write(tmp_path / "Scer.omark.sum", OMARK),
        write(
            tmp_path / "Scer.functions.tsv",
            "gene\tname\tdescription\tcog\tgo\tec\tkegg_ko\tpfam\tinterpro\n"
            "Scer_000010\tCOX4\tcytochrome c oxidase\tC\tGO:0004129\tNA\tK02263\tCOX4\tIPR004203\n"
            "Scer_000020\tNA\tNA\tNA\tNA\tNA\tNA\tPF00001\tNA\n",
        ),
        write(
            tmp_path / "Scer.mito.tsv",
            "gene\tname\tkind\tsequence\tstart\tend\tstrand\texons\n"
            "Scer_mt_cox1\tcox1\tprotein\tScer_chrM\t13818\t26701\t+\t8\n"
            "Scer_mt_rns\trns\trRNA\tScer_chrM\t6546\t8194\t+\t1\n"
            "Scer_mt_trnP(ugg)\ttrnP(ugg)\ttRNA\tScer_chrM\t731\t802\t+\t1\n",
        ),
    ]
    found = sort_files(files, "Scer")
    assert found.genetic_code and found.omark and found.functions and found.mito
    report = build("Scer", None, files)
    annotation = report.sections["annotation"]
    assert annotation["genetic_code"] == 1
    assert annotation["genetic_code_verdict"] == "inferred"
    assert annotation["omark_single"] == 95.34
    assert annotation["omark_missing"] == 2.39
    assert annotation["omark_consistent"] == 91.32
    assert annotation["omark_unknown"] == 6.72
    assert annotation["genes_with_function"] == 2
    assert annotation["genes_named"] == 1
    assert annotation["genes_with_go"] == 1
    assert report.sections["mitochondrion"] == {
        "sequence": "Scer_chrM",
        "genes": 3,
        "proteins": 1,
        "rrnas": 1,
        "trnas": 1,
        "other_rnas": 0,
    }
    assert report.tables["mitochondrion"].rows[0] == (
        "cox1",
        "protein",
        13818,
        26701,
        "+",
        8,
    )


def test_an_omark_summary_without_numbers(tmp_path: Path, caplog):
    files = [write(tmp_path / "Scer.omark.sum", "#nothing here\n")]
    report = build("Scer", None, files)
    assert report.sections["annotation"]["omark_single"] is None
    assert "no OMArk summary" in caplog.text


def test_the_karyotype_and_the_ploidy_plots(files, tmp_path: Path):
    """barrnap's rDNA, the ploidy's tables: the page's karyotype and plots."""
    extra = tmp_path / "extra"
    extra.mkdir()
    gff = extra / "Scer_euk.gff"
    gff.write_text(
        "##gff-version 3\n"
        "Scer_chr02\tbarrnap:0.9\trRNA\t450000\t451800\t0\t-\t.\tName=18S_rRNA\n"
        "Scer_chr02\tbarrnap:0.9\trRNA\t452400\t455800\t0\t-\t.\tName=28S_rRNA\n",
        encoding="ascii",
    )
    table = extra / "Scer.ploidy.tsv"
    table.write_text(
        "sequence\trole\tlength_bp\tdepth_ont\tcopies_ont\taneuploidy\n"
        "Scer_chr01\tchromosome\t1500000\t40.0\t2.00\tnone\n"
        "Scer_chr02\tchromosome\t1000000\t60.0\t3.00\tgain\n"
        "Scer_chrM\torganelle\t85000\t900.0\t45.00\tNA\n",
        encoding="ascii",
    )
    balance = extra / "Scer.allele_balance.tsv"
    balance.write_text("balance\tont\n0.00\t1\n0.48\t40\n", encoding="ascii")
    summary = extra / "Scer.ploidy.json"
    summary.write_text(
        json.dumps(
            {
                "declared": 2,
                "ploidy": 2,
                "balance": {"ont": {"per_kb": 1.2, "ploidy": 2}},
            }
        ),
        encoding="ascii",
    )
    found = sort_files([*files, gff, table, balance, summary], "Scer")
    assert (found.rrna, found.ploidy_table, found.allele_balance) == (
        gff,
        table,
        balance,
    )
    report = build("Scer", "poolA", [*files, gff, table, balance, summary])
    assert report.sections["genome"]["rdna_loci"] == 1
    rows = {row[0]: row for row in report.tables["chromosomes"].rows}
    assert rows["Scer_chr02"][-1] == (450000 + 455800) // 2
    assert rows["Scer_chr01"][-1] is None
    karyotype = report.plots["plot-karyotype"]["data"]
    assert [trace["name"] for trace in karyotype] == [
        "Sequence",
        "Telomere",
        "Centromere",
        "rDNA",
    ]
    copies = report.plots["plot-copies"]
    assert copies["data"][0]["x"] == ["Scer_chr01", "Scer_chr02"]
    assert copies["layout"]["shapes"][0]["y0"] == 2
    assert report.plots["plot-balance"]["data"][0]["y"] == [1, 40]
    assert "plot-libraries" in report.plots
    # The page: its sections, its plots' places, its labels.
    outdir = tmp_path / "out"
    arguments = ["report", *map(str, [*files, gff, table, balance, summary]), "-p", "Scer", "--pool", "poolA", "-o", str(outdir)]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    page = (outdir / "Scer.report.html").read_text()
    for anchor in ('id="contigs"', 'id="pool"', 'id="chromosomes"', 'id="ploidy"', 'id="plot-karyotype"', 'id="plot-copies"'):  # fmt: skip
        assert anchor in page
    assert "rDNA loci" in page and "Telomere to telomere" in page
    # A species without its ploidy's tables: its section, no plot.
    plain = build("Scer", "poolA", [*files, summary])
    assert "ploidy" in plain.sections and "plot-copies" not in plain.plots
