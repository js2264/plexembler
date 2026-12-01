"""`plexembler select`: a step's candidates, their checks, and the one kept."""

import gzip
import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.select import (
    Busco,
    Candidate,
    KmerChange,
    choose_assembly,
    choose_polish,
    copy_sequence,
    read_busco,
    read_candidates,
    read_gfastats,
    read_kmer_change,
    read_qv,
)

BUSCO_TXT = """# BUSCO version is: 6.1.0
# The lineage dataset is: saccharomycetes_odb12 (Creation date: 2025-07-01, number of genomes: 120, number of BUSCOs: 2137)

    ***** Results: *****

    C:{c}%[S:{s}%,D:{d}%],F:0.3%,M:1.2%,n:2137
    2105    Complete BUSCOs (C)
"""

COMPLEASM = """## lineage: saccharomycetes_odb10
S:97.90%, 2092
D:0.61%, 13
F:0.20%, 4
I:0.00%, 0
M:1.29%, 28
N:2137
"""

GFASTATS_TABULAR = """# scaffolds\t17
Total scaffold length\t12071326
# contigs\t{contigs}
Contig N50\t{n50}
Total contig length\t12071326
Largest contig\t1531933
GC content %\t38.15
"""


def summary(tmp_path: Path, name: str, c=98.5, s=97.9, d=0.6) -> Path:
    path = tmp_path / f"short_summary.{name}.txt"
    path.write_text(BUSCO_TXT.format(c=c, s=s, d=d), encoding="utf-8")
    return path


def merqury(tmp_path: Path, name: str, qv: str) -> Path:
    path = tmp_path / f"{name}.qv"
    path.write_text(f"{name}\t120\t12000000\t{qv}\t3.4e-05\n", encoding="utf-8")
    return path


def gfastats(tmp_path: Path, name: str, contigs=17, n50=924431) -> Path:
    path = tmp_path / f"{name}.assembly_summary"
    path.write_text(GFASTATS_TABULAR.format(contigs=contigs, n50=n50), "utf-8")
    return path


def kmers(tmp_path: Path, name: str, fixed: int, introduced: int) -> Path:
    path = tmp_path / f"{name}.kmers.tsv"
    path.write_text(f"fixed\tintroduced\n{fixed}\t{introduced}\n", "utf-8")
    return path


def fasta(tmp_path: Path, name: str) -> Path:
    path = tmp_path / f"{name}.fa.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(f">Scer_{name}_1\nACGT\n")
    return path


def table(tmp_path: Path, rows: list[dict[str, str]]) -> Path:
    path = tmp_path / "candidates.tsv"
    header = ["candidate", "fasta", "busco", "qv", "stats", "kmers"]
    lines = ["\t".join(header)]
    lines += ["\t".join(row.get(key, "") for key in header) for row in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def candidate_row(tmp_path, name, s=97.9, d=0.6, qv="45.2", n50=924431):
    return {
        "candidate": name,
        "fasta": fasta(tmp_path, name).name,
        "busco": summary(tmp_path, name, c=s + d, s=s, d=d).name,
        "qv": merqury(tmp_path, name, qv).name,
        "stats": gfastats(tmp_path, name, n50=n50).name,
    }


def run(*arguments: str):
    return CliRunner().invoke(cli, ["select", *arguments])


def test_busco_txt_json_and_compleasm(tmp_path: Path):
    busco = read_busco(summary(tmp_path, "flye"))
    assert busco == Busco(98.5, 97.9, 0.6, 0.3, 1.2, 2137)
    as_json = tmp_path / "short_summary.json"
    as_json.write_text(
        json.dumps(
            {
                "results": {
                    "one_line_summary": "C:90.0%[S:89.0%,D:1.0%],F:2.0%,M:8.0%,n:100"
                }
            }
        ),
        encoding="utf-8",
    )
    assert read_busco(as_json).single == 89.0
    compleasm = tmp_path / "summary.txt"
    compleasm.write_text(COMPLEASM, encoding="utf-8")
    assert read_busco(compleasm) == Busco(
        pytest.approx(98.51), 97.9, 0.61, 0.2, 1.29, 2137
    )
    nothing = tmp_path / "nothing.txt"
    nothing.write_text("no summary here\n", encoding="utf-8")
    with pytest.raises(ValueError, match="neither a BUSCO nor a compleasm"):
        read_busco(nothing)


def test_qv_and_gfastats(tmp_path: Path):
    assert read_qv(merqury(tmp_path, "a", "45.67")) == 45.67
    assert read_qv(merqury(tmp_path, "b", "inf")) == float("inf")
    empty = tmp_path / "empty.qv"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="no QV"):
        read_qv(empty)
    stats = read_gfastats(gfastats(tmp_path, "a", contigs=17, n50=924431))
    assert stats["contigs"] == 17
    assert stats["contig_n50"] == 924431
    assert stats["gc_percent"] == 38.15
    # gfastats' default, human-readable summary reads as well.
    plain = tmp_path / "plain.assembly_summary"
    plain.write_text("+++Assembly summary+++: \n# contigs: 3\nContig N50: n/a\n")
    assert read_gfastats(plain) == {"contigs": 3}


def test_the_rules_in_order(tmp_path: Path):
    def make(name, single=None, qv=None, n50=None):
        busco = Busco(single + 1, single, 1, 0, 0, 100) if single is not None else None
        stats = {"contig_n50": n50} if n50 is not None else {}
        return Candidate(name, tmp_path / name, busco, qv, stats)

    # BUSCO decides first, then QV, then N50; ties within the tolerances.
    assert (
        choose_assembly([make("a", 97, 40, 1), make("b", 98, 30, 1)]).kept.name == "b"
    )
    tie = choose_assembly([make("a", 97.8, 40, 1), make("b", 98, 30, 1)])
    assert (tie.kept.name, tie.reason) == ("a", "the highest QV")
    n50 = choose_assembly([make("a", 98, 40.5, 5), make("b", 98, 40, 9)])
    assert (n50.kept.name, n50.reason) == ("b", "the longest contig N50")
    # A number one candidate lacks leaves its rule out.
    lacking = choose_assembly([make("a", None, 40, 1), make("b", 98, 30, 1)])
    assert (lacking.kept.name, lacking.reason) == ("a", "the highest QV")
    # An infinite QV (no error found) beats every finite one.
    assert (
        choose_assembly([make("a", 98, float("inf")), make("b", 98, 60)]).kept.name
        == "a"
    )
    # A tie on every rule keeps the first.
    same = choose_assembly([make("a", 98, 40, 1), make("b", 98, 40, 1)])
    assert same.reason.startswith("a tie on every rule")
    assert choose_assembly([make("a")]).reason == "the only candidate"
    named = choose_assembly([make("a", 98), make("b", 10)], keep="b")
    assert (named.kept.name, named.reason) == ("b", "named by the samplesheet")
    with pytest.raises(ValueError, match="no candidate 'c'"):
        choose_assembly([make("a"), make("b")], keep="c")


def test_select_writes_the_kept_sequence_and_the_table(tmp_path: Path):
    rows = [
        candidate_row(tmp_path, "flye", s=97.9, qv="45.2", n50=900_000),
        candidate_row(tmp_path, "hifiasm", s=96.0, qv="50.1", n50=1_200_000),
    ]
    outdir = tmp_path / "out"
    result = run(str(table(tmp_path, rows)), "-p", "Scer", "-o", str(outdir))
    assert result.exit_code == 0, result.output
    with gzip.open(outdir / "Scer.assembly.fa.gz", "rt") as handle:
        assert handle.read().startswith(">Scer_flye_1")
    lines = (outdir / "Scer.assembly.selection.tsv").read_text().splitlines()
    assert lines[0].split("\t")[:3] == ["candidate", "kept", "busco_complete"]
    flye = dict(zip(lines[0].split("\t"), lines[1].split("\t"), strict=True))
    assert flye["kept"] == "yes"
    assert flye["busco_single"] == "97.9"
    assert flye["qv"] == "45.20"
    assert flye["contig_n50"] == "900000"
    assert flye["reason"] == "the most single-copy complete BUSCOs"
    assert lines[2].split("\t")[1] == "no"
    multiqc = (outdir / "Scer.assembly_selection_mqc.tsv").read_text()
    assert "# id: 'plexembler_assembly_selection'" in multiqc
    assert "Scer_hifiasm\tno\t96.0" in multiqc
    (log,) = outdir.glob("Scer.plexembler_*.log")
    assert "Kept flye for Scer" in log.read_text()


def test_keep_and_force(tmp_path: Path, plain):
    rows = [candidate_row(tmp_path, "flye"), candidate_row(tmp_path, "hifiasm", s=50)]
    candidates = table(tmp_path, rows)
    outdir = tmp_path / "out"
    result = run(str(candidates), "-p", "Scer", "-o", str(outdir), "-k", "hifiasm")
    assert result.exit_code == 0, result.output
    with gzip.open(outdir / "Scer.assembly.fa.gz", "rt") as handle:
        assert ">Scer_hifiasm_1" in handle.read()
    again = run(str(candidates), "-p", "Scer", "-o", str(outdir))
    assert again.exit_code == 1
    assert "--force" in plain(again.output)
    missing = run(
        str(candidates), "-p", "Scer", "-o", str(outdir), "-k", "x", "--force"
    )
    assert missing.exit_code == 1
    assert "no candidate 'x'" in plain(missing.output)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("name\tfasta\nflye\ta.fa\n", "no column candidate"),
        ("candidate\tfasta\n", "no candidate"),
        ("candidate\tfasta\nflye\ta.fa\nflye\tb.fa\n", "there twice"),
        ("candidate\tfasta\nflye\tNA\n", "has no sequence"),
    ],
)
def test_malformed_tables_fail(tmp_path: Path, text: str, message: str, plain):
    path = tmp_path / "candidates.tsv"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        read_candidates(path)
    result = run(str(path), "-p", "Scer", "-o", str(tmp_path / "out"))
    assert result.exit_code == 1
    assert message in plain(result.output)


def test_missing_checks_are_empty_cells(tmp_path: Path):
    rows = [{"candidate": "flye", "fasta": fasta(tmp_path, "flye").name, "qv": "NA"}]
    (candidate,) = read_candidates(table(tmp_path, rows))
    assert (candidate.busco, candidate.qv, candidate.stats) == (None, None, {})


def test_copy_sequence_compresses_as_named(tmp_path: Path):
    plain = tmp_path / "a.fa"
    plain.write_text(">a\nAC\n", encoding="utf-8")
    copy_sequence(plain, tmp_path / "b.fa.gz")
    with gzip.open(tmp_path / "b.fa.gz", "rt") as handle:
        assert handle.read() == ">a\nAC\n"
    copy_sequence(tmp_path / "b.fa.gz", tmp_path / "c.fa")
    assert (tmp_path / "c.fa").read_text() == ">a\nAC\n"
    copy_sequence(plain, tmp_path / "d.fa")
    assert (tmp_path / "d.fa").read_text() == ">a\nAC\n"


def test_a_species_id_is_checked(tmp_path: Path):
    rows = [candidate_row(tmp_path, "flye")]
    result = run(str(table(tmp_path, rows)), "-p", "S_cer", "-o", str(tmp_path / "o"))
    assert result.exit_code == 2


def test_the_polishing_step(tmp_path: Path):
    def make(name, qv):
        return Candidate(name, tmp_path / name, qv=qv)

    better = choose_polish(
        [make("draft", 40), make("polypolish", 44), make("pypolca", 46)]
    )
    assert (better.kept.name, better.reason) == (
        "pypolca",
        "a higher QV than the draft's",
    )
    worse = choose_polish([make("draft", 40), make("polypolish", 39.5)])
    assert (worse.kept.name, worse.reason) == ("draft", "no polishing raised the QV")
    assert choose_polish([make("draft", 40), make("p", 40.5)], 1.0).kept.name == "draft"
    assert choose_polish([make("draft", None), make("p", 41)]).kept.name == "p"
    assert choose_polish([make("draft", 40)]).reason == "the only candidate"
    rows = [
        {
            "candidate": "draft",
            "fasta": fasta(tmp_path, "draft").name,
            "qv": merqury(tmp_path, "draft", "38.0").name,
        },
        {
            "candidate": "polished",
            "fasta": fasta(tmp_path, "polished").name,
            "qv": merqury(tmp_path, "polished", "45.0").name,
        },
    ]
    outdir = tmp_path / "out"
    result = run(
        str(table(tmp_path, rows)), "-s", "polish", "-p", "Scer", "-o", str(outdir)
    )
    assert result.exit_code == 0, result.output
    assert (
        (outdir / "Scer.polish.selection.tsv")
        .read_text()
        .splitlines()[2]
        .startswith("polished\tyes")
    )
    with pytest.raises(ValueError, match="no rules for the step"):
        from plexembler.select import select

        select(table(tmp_path, rows), outdir, "Scer", "curation")


def test_the_changed_kmers(tmp_path: Path):
    assert read_kmer_change(kmers(tmp_path, "a", 2233, 147)) == KmerChange(2233, 147)
    assert KmerChange(920, 211).net == 709
    for name, text in (("none", ""), ("words", "fixed\tintroduced\nmany\t1\n")):
        path = tmp_path / f"{name}.kmers.tsv"
        path.write_text(text, encoding="utf-8")
        with pytest.raises(ValueError, match="k-mer counts"):
            read_kmer_change(path)


def test_the_polishing_step_by_the_changed_kmers(tmp_path: Path):
    def make(name, change=None, qv=None):
        return Candidate(name, tmp_path / name, qv=qv, kmers=change)

    # The held-out pairs judge each polishing where it changed the draft: the
    # largest margin of fixed over introduced k-mers wins, whatever the QVs.
    kept = choose_polish(
        [
            make("draft", qv=18.47),
            make("polypolish", KmerChange(2221, 147), qv=18.54),
            make("pypolca", KmerChange(2233, 147), qv=18.54),
        ],
        qv_tolerance=0.1,
    )
    assert (kept.kept.name, kept.reason) == (
        "pypolca",
        "the held-out reads lack 2233 of the draft's k-mers it removed and 147 of "
        "those it made",
    )
    # A tie keeps the earlier polishing, the one that changed less.
    tie = choose_polish(
        [make("draft"), make("p1", KmerChange(10, 2)), make("p2", KmerChange(12, 4))]
    )
    assert tie.kept.name == "p1"
    # A polishing that made as many unsupported k-mers as it removed, or more,
    # is not kept, nor one that changed nothing.
    for change in (KmerChange(30, 30), KmerChange(5, 40), KmerChange(0, 0)):
        harm = choose_polish([make("draft", qv=40), make("p", change, qv=41)])
        assert (harm.kept.name, harm.reason) == (
            "draft",
            "no polishing removed more k-mers the held-out reads lack than it made",
        )
    # Without counts for every polishing, the QVs decide.
    partial = choose_polish(
        [make("draft", qv=40), make("p1", KmerChange(1, 0), qv=40), make("p2", qv=45)]
    )
    assert (partial.kept.name, partial.reason) == ("p2", "a higher QV than the draft's")


def test_select_writes_the_changed_kmers(tmp_path: Path):
    rows = [
        {"candidate": "draft", "fasta": fasta(tmp_path, "draft").name},
        {
            "candidate": "polypolish",
            "fasta": fasta(tmp_path, "polypolish").name,
            "kmers": kmers(tmp_path, "polypolish", 873, 81).name,
        },
        {
            "candidate": "pypolca",
            "fasta": fasta(tmp_path, "pypolca").name,
            "kmers": kmers(tmp_path, "pypolca", 920, 108).name,
        },
    ]
    outdir = tmp_path / "out"
    result = run(
        str(table(tmp_path, rows)), "-s", "polish", "-p", "Spar", "-o", str(outdir)
    )
    assert result.exit_code == 0, result.output
    lines = (outdir / "Spar.polish.selection.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    rows_by_name = {
        line.split("\t")[0]: dict(zip(header, line.split("\t"), strict=True))
        for line in lines[1:]
    }
    assert rows_by_name["draft"]["kmers_fixed"] == "NA"
    assert rows_by_name["pypolca"]["kept"] == "yes"
    assert rows_by_name["pypolca"]["kmers_fixed"] == "920"
    assert rows_by_name["pypolca"]["kmers_introduced"] == "108"
    multiqc = (outdir / "Spar.polish_selection_mqc.tsv").read_text()
    assert "\tK-mers fixed\tK-mers introduced" in multiqc
    assert "Spar_polypolish\tno\tNA\tNA\tNA\tNA\tNA\t873\t81" in multiqc


def scaffold_candidate(
    folder: Path,
    name: str,
    sequences: list[tuple[str, int, str]],
    agp: list[tuple[str, list[str]]] | None = None,
    telomeres: dict[str, str] | None = None,
) -> dict[str, str]:
    """A scaffolding candidate's files: its table of names, its AGP (each
    sequence's contigs, in order) and its telomeres."""
    where = folder / name
    where.mkdir(parents=True, exist_ok=True)
    names = where / "Scer.names.tsv"
    names.write_text(
        "name\toriginal_name\tlength_bp\trole\n"
        + "".join(f"{n}\t{n}\t{length}\t{role}\n" for n, length, role in sequences),
        encoding="utf-8",
    )
    row = {"candidate": name, "names": str(names)}
    if agp is not None:
        lines = []
        for sequence, contigs in agp:
            for part, contig in enumerate(contigs, start=1):
                if part > 1:
                    lines.append(
                        f"{sequence}\t11\t110\t{part}\tN\t100\tscaffold\tyes\tproximity_ligation"
                    )
                lines.append(f"{sequence}\t1\t10\t{part}\tW\t{contig}\t1\t10\t+")
        (where / "Scer.agp").write_text("\n".join(lines) + "\n", encoding="utf-8")
        row["agp"] = str(where / "Scer.agp")
    if telomeres is not None:
        table = where / "Scer.telomeres.tsv"
        table.write_text(
            "sequence\tlength_bp\tleft_bp\tright_bp\ttelomeres\tinternal\tfusions\n"
            + "".join(f"{n}\t0\t0\t0\t{t}\t0\t0\n" for n, t in telomeres.items()),
            encoding="utf-8",
        )
        row["telomeres"] = str(table)
    return row


def scaffold_table(folder: Path, rows: list[dict[str, str]], joins: str) -> Path:
    junctions = folder / "Scer.junctions.tsv"
    junctions.write_text(
        "scaffold\tposition\tleft_contig\tright_contig\tobserved\texpected\tratio\tverdict\n"
        + joins,
        encoding="utf-8",
    )
    columns = ["candidate", "fasta", "names", "agp", "telomeres", "joins"]
    lines = ["\t".join(columns)]
    for row in rows:
        row = {**row, "joins": str(junctions) if "agp" in row else ""}
        lines.append("\t".join(row.get(c, "") for c in columns))
    path = folder / "candidates.tsv"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_the_scaffolding_step(tmp_path: Path):
    """YaHS joins chrI to chrII end to end, a thin join: its fused scaffold has
    a telomere at each end, but cannot count as T2T; the contigs, three
    chromosomes as n_chromosomes says, are kept."""
    from plexembler.select import choose_scaffold, read_candidates

    yahs = scaffold_candidate(
        tmp_path,
        "yahs",
        [("Spom_chr01", 10_200_000, "chromosome"), ("Spom_chr02", 2_500_000, "chromosome"),
         ("Spom_chr03", 55_000, "chromosome"), ("Spom_chrM", 19_000, "organelle")],
        agp=[("Spom_chr01", ["c2", "c1"]), ("Spom_chr02", ["c3"]), ("Spom_chr03", ["c4"])],
        telomeres={"Spom_chr01": "both", "Spom_chr02": "none", "Spom_chr03": "none"},
    )  # fmt: skip
    contigs = scaffold_candidate(
        tmp_path,
        "contigs",
        [("Spom_chr01", 5_600_000, "chromosome"), ("Spom_chr02", 4_600_000, "chromosome"),
         ("Spom_chr03", 2_500_000, "chromosome"), ("Spom_unplaced_01", 55_000, "unplaced")],
        telomeres={"Spom_chr01": "left", "Spom_chr02": "right", "Spom_chr03": "none"},
    )  # fmt: skip
    joins = "scaffold_1\t4624131\tc2\tc1\t0\t0.0\tNA\tthin\n"
    candidates = read_candidates(scaffold_table(tmp_path, [yahs, contigs], joins))
    genome = candidates[0].layout
    assert genome.joins == {"Spom_chr01": ["thin"], "Spom_chr02": [], "Spom_chr03": []}
    assert genome.t2t == 0 and genome.unsupported == 0 and genome.long(100_000) == 2
    assert genome.n50 == 10_200_000 and candidates[1].layout.n50 == 4_600_000
    choice = choose_scaffold(candidates, n_chromosomes=3)
    assert (
        choice.kept.name == "contigs" and "nearest n_chromosomes (3)" in choice.reason
    )
    # Without n_chromosomes, N50 decides: YaHS's.
    choice = choose_scaffold(candidates)
    assert choice.kept.name == "yahs" and choice.reason == "the longest scaffold N50"
    # Its join supported, YaHS's scaffold is T2T, and kept.
    supported = "scaffold_1\t4624131\tc1\tc2\t300\t280.0\t1.07\tsupported\n"
    candidates = read_candidates(scaffold_table(tmp_path, [yahs, contigs], supported))
    assert candidates[0].layout.t2t == 1
    choice = choose_scaffold(candidates, n_chromosomes=3)
    assert choice.kept.name == "yahs" and "telomere to telomere" in choice.reason
    # An unsupported join left in a candidate rules it out.
    unsupported = "scaffold_1\t4624131\tc2\tc1\t0\t280.0\t0.0\tunsupported\n"
    candidates = read_candidates(scaffold_table(tmp_path, [yahs, contigs], unsupported))
    assert choose_scaffold(candidates).reason == "no unsupported join"
    # The samplesheet's choice; the only candidate; a candidate without names.
    assert choose_scaffold(candidates, keep="yahs").kept.name == "yahs"
    assert choose_scaffold(candidates[1:]).reason == "the only candidate"
    candidates[1].layout = None
    with pytest.raises(ValueError, match="has no table of names"):
        choose_scaffold(candidates)


def test_a_tie_on_every_scaffolding_rule(tmp_path: Path):
    from plexembler.select import choose_scaffold, read_candidates

    same = [("Scer_chr01", 200_000, "chromosome")]
    rows = [scaffold_candidate(tmp_path, n, same) for n in ("yahs", "contigs")]
    candidates = read_candidates(scaffold_table(tmp_path, rows, ""))
    choice = choose_scaffold(candidates, n_chromosomes=1)
    assert choice.kept.name == "yahs" and choice.reason.startswith("a tie")
    from plexembler.select import Layout

    assert Layout().n50 == 0


def test_the_scaffolding_command(tmp_path: Path, caplog):
    yahs = scaffold_candidate(
        tmp_path,
        "yahs",
        [("Scer_chr01", 300_000, "chromosome"), ("Scer_chr02", 250_000, "chromosome")],
        agp=[("Scer_chr01", ["a", "b"]), ("Scer_chr02", ["c"])],
        telomeres={"Scer_chr01": "both", "Scer_chr02": "both"},
    )
    contigs = scaffold_candidate(
        tmp_path,
        "contigs",
        [("Scer_chr01", 250_000, "chromosome"), ("Scer_chr02", 200_000, "chromosome"),
         ("Scer_chr03", 100_000, "chromosome")],
        telomeres={"Scer_chr01": "right", "Scer_chr02": "both", "Scer_chr03": "left"},
    )  # fmt: skip
    table = scaffold_table(
        tmp_path,
        [yahs, contigs],
        "scaffold_1\t250000\ta\tb\t500\t480.0\t1.04\tsupported\n",
    )
    outdir = tmp_path / "out"
    arguments = ["select", str(table), "-s", "scaffold", "-p", "Scer", "-o", str(outdir), "--n-chromosomes", "3"]  # fmt: skip
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    assert not (outdir / "Scer.scaffold.fa.gz").exists()
    rows = [
        r.split("\t")
        for r in (outdir / "Scer.scaffold.selection.tsv").read_text().splitlines()
    ]
    assert rows[0][:12] == [
        "candidate", "kept", "sequences", "chromosomes", "long_scaffolds", "n_chromosomes",
        "t2t", "joins", "unsupported_joins", "thin_joins", "scaffold_n50", "total_length",
    ]  # fmt: skip
    assert rows[1][:12] == ["yahs", "yes", "2", "2", "2", "3", "2", "1", "0", "0", "300000", "550000"]  # fmt: skip
    assert rows[1][12].startswith("the most chromosomes telomere to telomere")
    multiqc = (outdir / "Scer.scaffold_selection_mqc.tsv").read_text()
    assert "Scer_yahs\tyes\t2\t2\t1\t0\t300000" in multiqc
    log = next(outdir.glob("Scer.plexembler_*.log")).read_text()
    assert "2 scaffolds of 100000 bases or more, where n_chromosomes is 3" in log
    # A genome's candidates have no sequence for another step to keep.
    from plexembler.select import select

    with pytest.raises(ValueError, match="kept has no sequence"):
        select(table, tmp_path / "other", "Scer", "assembly")
