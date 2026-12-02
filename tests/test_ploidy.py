"""`plexembler ploidy`: copies from depth, the allele balance's ploidy, Smudgeplot."""

import gzip
import json
import random
from pathlib import Path

import pytest
from click.testing import CliRunner

from plexembler.cli import cli
from plexembler.ploidy import (
    MIN_WINDOWS,
    PLOIDIES,
    Sequence,
    Site,
    count_copies,
    fit,
    folded,
    heterozygous,
    judge,
    read_sequences,
    read_sites,
    read_smudgeplot,
    read_windows,
    smudge_ploidy,
    weigh,
    write_outputs,
)

#: A haploid genome of two chromosomes and its mitochondrion: chr02 in two
#: copies (a disome), the mitochondrion at 40 times the chromosomes' depth.
NAMES = (
    "name\toriginal_name\tlength_bp\trole\n"
    "Scer_chr01\tscaffold_1\t200000\tchromosome\n"
    "Scer_chr02\tscaffold_2\t100000\tchromosome\n"
    "Scer_chrM\tctg9\t80000\torganelle\n"
    "Scer_unplaced_1\tctg7\t5000\tunplaced\n"
)

#: Smudgeplot 0.5's report: a diploid's.
SMUDGE_REPORT = (
    "dataset\ttotal_kmers\ttotal_error_kmers\tAB\tAAB\tAAAB\tAABB\t4A1B\n"
    "Scer.smu\t600426\t0\t529202\t0.0\t1200.0\t0.0\t0.0\n"
)


def write_names(path: Path) -> Path:
    path.write_text(NAMES, encoding="ascii")
    return path


def write_windows(path: Path, depths: dict[str, float], seed: int = 1) -> Path:
    """mosdepth's windows of 10 kb, each depth around the sequence's."""
    rng = random.Random(seed)
    lengths = {"Scer_chr01": 200_000, "Scer_chr02": 100_000, "Scer_chrM": 80_000}
    with gzip.open(path, "wt") as sink:
        for name, length in lengths.items():
            for start in range(0, length, 10_000):
                depth = depths[name] * rng.uniform(0.9, 1.1)
                sink.write(f"{name}\t{start}\t{start + 10_000}\t{depth:.2f}\n")
    return path


def simulate(fractions: list[float], count: int, depth: int = 40, seed: int = 1):
    """Heterozygous sites, their second allele drawn at one of ``fractions``."""
    rng = random.Random(seed)
    sites = []
    for index in range(count):
        reads = max(10, int(rng.gauss(depth, depth / 4)))
        fraction = rng.choice(fractions)
        alternate = sum(rng.random() < fraction for _ in range(reads))
        sites.append(
            Site("Scer_chr01", index, reads, min(alternate, reads - alternate))
        )
    return sites


def write_vcf(path: Path, sites: list[Site], caller: str = "clair3") -> Path:
    """The sites as a caller's VCF: Clair3's FORMAT, or bcftools' over two
    samples, each with half the reads."""
    lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + ("SAMPLE" if caller == "clair3" else "lib1\tlib2"),
    ]
    for site in sites:
        major = site.depth - site.minor
        if caller == "clair3":
            sample = f"0/1:20:{site.depth}:{major},{site.minor}:0.5"
            lines.append(
                f"{site.sequence}\t{site.position}\t.\tA\tC\t20\tPASS\tP\t"
                f"GT:GQ:DP:AD:AF\t{sample}"
            )
        else:
            first = f"0/1:{major // 2},{site.minor // 2}"
            second = f"0/1:{major - major // 2},{site.minor - site.minor // 2}"
            lines.append(
                f"{site.sequence}\t{site.position}\t.\tA\tC\t20\t.\tDP=1\t"
                f"GT:AD\t{first}\t{second}"
            )
    with gzip.open(path, "wt") as sink:
        sink.write("\n".join(lines) + "\n")
    return path


def test_the_names_read(tmp_path: Path):
    sequences = read_sequences(write_names(tmp_path / "names.tsv"))
    assert [s.role for s in sequences] == [
        "chromosome",
        "chromosome",
        "organelle",
        "unplaced",
    ]
    assert sequences[0] == Sequence("Scer_chr01", "chromosome", 200_000)
    bad = tmp_path / "bad.tsv"
    bad.write_text("name\tlength_bp\nScer_chr01\t10\n", encoding="ascii")
    with pytest.raises(ValueError, match="no column role"):
        read_sequences(bad)
    none = tmp_path / "none.tsv"
    none.write_text("name\trole\tlength_bp\nScer_chrM\torganelle\t10\n")
    with pytest.raises(ValueError, match="no chromosome"):
        read_sequences(none)


def test_copies_by_depth(tmp_path: Path):
    sequences = read_sequences(write_names(tmp_path / "names.tsv"))
    windows = read_windows(
        write_windows(
            tmp_path / "Scer.ont.regions.bed.gz",
            {"Scer_chr01": 30.0, "Scer_chr02": 60.0, "Scer_chrM": 1_200.0},
        )
    )
    assert len(windows["Scer_chr01"]) == 20
    copies = count_copies("ont", windows, sequences, 1)
    # The chromosomes' windows: 20 at 30, 10 at 60; their median, 30's.
    assert copies.median == pytest.approx(30, rel=0.1)
    assert copies.copies["Scer_chr01"] == pytest.approx(1, abs=0.1)
    assert copies.copies["Scer_chr02"] == pytest.approx(2, abs=0.2)
    assert copies.copies["Scer_chrM"] == pytest.approx(40, rel=0.1)
    found = judge("Scer", sequences, {"ont": windows}, {}, None, 1)
    assert found.aneuploidy("Scer_chr01") == "none"
    assert found.aneuploidy("Scer_chr02") == "gain"
    assert [s.name for s in found.aneuploid] == ["Scer_chr02"]
    # A second library that disagrees: uncertain.
    flat = read_windows(
        write_windows(
            tmp_path / "Scer.wgs.regions.bed.gz",
            {"Scer_chr01": 30.0, "Scer_chr02": 30.0, "Scer_chrM": 900.0},
        )
    )
    both = judge("Scer", sequences, {"ont": windows, "wgs": flat}, {}, None, 1)
    assert both.aneuploidy("Scer_chr02") == "uncertain"
    assert both.aneuploid == []
    # A diploid that lost a copy of chr01.
    lost = judge("Scer", sequences, {"ont": flat}, {}, None, 2)
    assert lost.ploidy == 2 and lost.aneuploidy("Scer_chr02") == "none"
    short = {"Scer_chr01": windows["Scer_chr01"], "Scer_chr02": [60.0] * 2}
    assert MIN_WINDOWS > 2
    assert judge("Scer", sequences, {"ont": short}, {}, None, 1).aneuploidy(
        "Scer_chr02"
    ) == ("NA")


def test_depth_refused(tmp_path: Path):
    sequences = read_sequences(write_names(tmp_path / "names.tsv"))
    with pytest.raises(ValueError, match="no window on the chromosomes"):
        count_copies("ont", {"other": [1.0]}, sequences, 1)
    with pytest.raises(ValueError, match="median depth is 0"):
        count_copies("ont", {"Scer_chr01": [0.0, 0.0]}, sequences, 1)
    bad = tmp_path / "bad.bed"
    bad.write_text("Scer_chr01\t0\tten\n", encoding="ascii")
    with pytest.raises(ValueError, match="not mosdepth's windows"):
        read_windows(bad)
    words = tmp_path / "words.bed"
    words.write_text("Scer_chr01\t0\t10\tdeep\n", encoding="ascii")
    with pytest.raises(ValueError, match="not mosdepth's windows"):
        read_windows(words)


def test_the_sites_read(tmp_path: Path):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n"
        # Two samples, their reads summed.
        "Scer_chr01\t10\t.\tA\tC\t50\tPASS\t.\tGT:AD\t0/1:10,4\t0/1:8,6\n"
        # Multi-allelic: the two main alleles.
        "Scer_chr01\t20\t.\tA\tC,G\t50\t.\t.\tGT:AD\t1/2:1,9,7\t./.:.\n"
        # An indel, a filtered site, a site without AD: left out.
        "Scer_chr01\t30\t.\tA\tAT\t50\tPASS\t.\tGT:AD\t0/1:5,5\t0/1:5,5\n"
        "Scer_chr01\t40\t.\tA\tC\t5\tLowQual\t.\tGT:AD\t0/1:5,5\t0/1:5,5\n"
        "Scer_chr01\t50\t.\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:10\t0/1:10\n"
        # bcftools' gVCF allele.
        "Scer_chr01\t60\t.\tA\tC,<*>\t50\tPASS\t.\tGT:AD\t0/1:6,5,0\t0/0:3,0,0\n",
        encoding="ascii",
    )
    sites = read_sites(vcf)
    assert [(s.position, s.depth, s.minor) for s in sites] == [
        (10, 28, 10),
        (20, 16, 7),
        (60, 14, 5),
    ]
    assert sites[0].balance == pytest.approx(10 / 28)


def test_the_heterozygous_sites():
    sites = [
        Site("Scer_chr01", 1, 40, 20),
        Site("Scer_chr01", 2, 40, 3),  # 7.5 %: an error
        Site("Scer_chr01", 3, 8, 4),  # too few reads
        Site("Scer_chr01", 4, 30, 2),  # too few on the second allele
        Site("Scer_chr01", 5, 400, 200),  # a collapsed repeat
        Site("Scer_chrM", 6, 40, 20),  # not a chromosome
        Site("Scer_chr01", 7, 36, 12),
    ]
    kept = heterozygous(sites, {"Scer_chr01"})
    assert [s.position for s in kept] == [1, 7]
    assert heterozygous([], {"Scer_chr01"}) == []


def test_the_folded_binomial():
    values = folded(20, 0.5)
    assert sum(values) == pytest.approx(1)
    # From 3 reads (MIN_MINOR) to 10: 9 the likeliest, either allele's.
    assert len(values) == 8
    assert max(values) == values[-2] > values[-1]
    # A third: the second allele's reads around 7 of 20.
    third = folded(20, 1 / 3)
    assert max(range(len(third)), key=lambda index: third[index]) + 3 == 7


@pytest.mark.parametrize(
    ("fractions", "ploidy"),
    [([0.5], 2), ([1 / 3, 2 / 3], 3), ([0.25, 0.5, 0.75], 4)],
)
def test_the_balance_tells_the_ploidy(fractions: list[float], ploidy: int):
    sites = heterozygous(simulate(fractions, 3_000), {"Scer_chr01"})
    fits = [fit(sites, p) for p in PLOIDIES]
    assert min(fits, key=lambda f: f.bic).ploidy == ploidy


def test_a_haploid_has_no_balance():
    sequences = [Sequence("Scer_chr01", "chromosome", 1_000_000)]
    # Thirty sites in a megabase: errors, or paralogues.
    balance = weigh("ont", simulate([0.5], 30), sequences)
    assert balance.ploidy == 1 and balance.fits == []
    assert balance.per_kb == pytest.approx(0.03, abs=0.01)
    # As many, in a short genome: still too few to fit.
    short = [Sequence("Scer_chr01", "chromosome", 10_000)]
    assert weigh("ont", simulate([0.5], 30), short).fits == []
    diploid = weigh("ont", simulate([0.5], 3_000), sequences)
    assert diploid.ploidy == 2 and len(diploid.fits) == len(PLOIDIES)


def test_smudgeplot(tmp_path: Path):
    assert [smudge_ploidy(n) for n in ("AB", "AAB", "AABB", "4A1B", "10A10B")] == [
        2,
        3,
        4,
        5,
        20,
    ]
    with pytest.raises(ValueError, match="not a smudge"):
        smudge_ploidy("ABC")
    report = tmp_path / "Scer.smudge_report.tsv"
    report.write_text(SMUDGE_REPORT, encoding="ascii")
    smudge = read_smudgeplot(report)
    assert smudge is not None
    assert (smudge.name, smudge.ploidy) == ("AB", 2)
    assert smudge.share == pytest.approx(529202 / 530402)
    empty = tmp_path / "empty.tsv"
    empty.write_text(
        "dataset\ttotal_kmers\ttotal_error_kmers\tAB\tAAB\nx\t0\t0\t0.0\t0.0\n"
    )
    assert read_smudgeplot(empty) is None
    short = tmp_path / "short.tsv"
    short.write_text("dataset\tAB\n", encoding="ascii")
    with pytest.raises(ValueError, match="not Smudgeplot's report"):
        read_smudgeplot(short)


def test_the_outputs(tmp_path: Path):
    sequences = read_sequences(write_names(tmp_path / "names.tsv"))
    windows = read_windows(
        write_windows(
            tmp_path / "ont.bed.gz",
            {"Scer_chr01": 30.0, "Scer_chr02": 45.0, "Scer_chrM": 600.0},
        )
    )
    # A diploid without its ploidy: the balance's counts the copies.
    sites = simulate([0.5], 2_000)
    smudge = read_smudgeplot(
        (tmp_path / "s.tsv").write_text(SMUDGE_REPORT) and tmp_path / "s.tsv"
    )
    found = judge("Scer", sequences, {"ont": windows}, {"wgs": sites}, smudge, None)
    assert found.ploidy == 2
    assert found.aneuploidy("Scer_chr02") == "gain"
    paths = write_outputs(found, tmp_path / "out", "Scer")
    rows = [line.split("\t") for line in paths["table"].read_text().splitlines()]
    assert rows[0] == [
        "sequence",
        "role",
        "length_bp",
        "depth_ont",
        "copies_ont",
        "heterozygous_wgs",
        "per_kb_wgs",
        "balance_wgs",
        "aneuploidy",
    ]
    assert [r[0] for r in rows[1:]] == ["Scer_chr01", "Scer_chr02", "Scer_chrM"]
    assert rows[2][4] == "3.00" or rows[2][-1] == "gain"
    assert rows[3][-1] == "NA" and rows[3][5] == "0"
    histogram = paths["balance"].read_text().splitlines()
    assert histogram[0] == "balance\twgs"
    assert len(histogram) == 26
    assert sum(int(line.split("\t")[1]) for line in histogram[1:]) == len(
        found.balances[0].sites
    )
    summary = json.loads(paths["json"].read_text())
    assert summary["ploidy"] == 2 and summary["declared"] is None
    assert summary["balance"]["wgs"]["ploidy"] == 2
    assert summary["smudgeplot"] == {"smudge": "AB", "ploidy": 2, "share": 0.9977}
    assert summary["aneuploid"][0]["sequence"] == "Scer_chr02"
    assert summary["organelles"]["Scer_chrM"]["ont"] == pytest.approx(40, rel=0.15)
    multiqc = paths["multiqc"].read_text().splitlines()
    assert multiqc[-1].split("\t")[:4] == ["Scer", "NA", "wgs:2", "2"]
    assert multiqc[-1].split("\t")[-1] == "1"


def test_the_command(tmp_path: Path, plain):
    names = write_names(tmp_path / "Scer.names.tsv")
    depth = write_windows(
        tmp_path / "Scer.ont.regions.bed.gz",
        {"Scer_chr01": 30.0, "Scer_chr02": 60.0, "Scer_chrM": 1_200.0},
    )
    clair3 = write_vcf(tmp_path / "Scer.ont.vcf.gz", simulate([0.5], 20))
    bcftools = write_vcf(
        tmp_path / "Scer.wgs.vcf.gz", simulate([1 / 3, 2 / 3], 2_000), "bcftools"
    )
    report = tmp_path / "Scer.smudge_report.tsv"
    report.write_text(SMUDGE_REPORT, encoding="ascii")
    outdir = tmp_path / "out"
    arguments = [
        "ploidy",
        str(names),
        "-p",
        "Scer",
        "-o",
        str(outdir),
        "-d",
        f"ont={depth}",
        "-c",
        f"ont={clair3}",
        "-c",
        f"wgs={bcftools}",
        "-s",
        str(report),
        "--ploidy",
        "1",
    ]
    result = CliRunner().invoke(cli, arguments)
    assert result.exit_code == 0, result.output
    log = plain(next(outdir.glob("Scer.plexembler_*.log")).read_text())
    assert "ont: 20 heterozygous sites" in log and "haploid, or homozygous" in log
    assert "wgs: " in log and "ploidy 3 (BIC" in log
    assert "Scer: wgs says ploidy 3, where the samplesheet gives 1" in log
    assert "Scer: Smudgeplot says ploidy 2, where the samplesheet gives 1" in log
    assert "Scer_chr02: gain, 1.8" in log
    assert "copies per cell (ont)" in log
    summary = json.loads((outdir / "Scer.ploidy.json").read_text())
    assert summary["declared"] == 1 and summary["ploidy"] == 1
    # Its outputs refused, then overwritten.
    assert CliRunner().invoke(cli, arguments).exit_code == 1
    assert CliRunner().invoke(cli, [*arguments, "--force"]).exit_code == 0
    # A diploid that is homozygous: said, not warned.
    result = CliRunner().invoke(
        cli,
        [
            "ploidy",
            str(names),
            "-p",
            "Scer",
            "-o",
            str(tmp_path / "homozygous"),
            "-c",
            f"ont={clair3}",
            "--ploidy",
            "2",
        ],
    )
    assert result.exit_code == 0, result.output
    log = plain(next((tmp_path / "homozygous").glob("*.log")).read_text())
    assert "finds no heterozygosity: homozygous, as a ploidy of 2 can be" in log
    assert "WARNING" not in log


def test_the_command_refused(tmp_path: Path, plain):
    names = write_names(tmp_path / "Scer.names.tsv")
    base = ["ploidy", str(names), "-p", "Scer", "-o", str(tmp_path / "out")]
    result = CliRunner().invoke(cli, base)
    assert result.exit_code == 2
    assert "Give --depth, --calls or --smudgeplot" in plain(result.output)
    result = CliRunner().invoke(cli, [*base, "-d", "ont"])
    assert result.exit_code == 2
    missing = CliRunner().invoke(cli, [*base, "-d", f"ont={tmp_path / 'none.bed'}"])
    assert missing.exit_code == 1
    assert "none.bed" in plain(missing.output)
