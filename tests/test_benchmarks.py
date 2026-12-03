"""The benchmark's scripts that publish it: its sets, flat, for a release's
assets (benchmarks/flatten.py), which test_full reads; and a run's time and
memory (benchmarks/timing.py), which the benchmarks page shows."""

import csv
import importlib.util
import re
import sys
from pathlib import Path
from types import ModuleType

import pytest

ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "benchmarks"


def script(name: str) -> ModuleType:
    """benchmarks/<name>.py, which is not a module of the package."""
    module_name = f"plexembler_benchmarks_{name}"
    spec = importlib.util.spec_from_file_location(
        module_name, BENCHMARKS / f"{name}.py"
    )
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    # Its dataclasses look their module up while it runs.
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def benchmark_set(tmp_path: Path) -> Path:
    """A set as make_benchmark_data.py writes one: its samplesheets name
    its files by their paths from its folder."""
    root = tmp_path / "easy"
    for path in ("ont/Scer.fastq.gz", "pool/hic_R1.fastq.gz", "pool/hic_R2.fastq.gz"):
        (root / path).parent.mkdir(parents=True, exist_ok=True)
        (root / path).write_text(path)
    (root / "species.csv").write_text(
        "species,pool,ont,ploidy\nScer,bench,ont/Scer.fastq.gz,1\n"
    )
    (root / "libraries.csv").write_text(
        "library,pool,type,fastq_1,fastq_2,enzymes\n"
        'bench-hic,bench,hic,pool/hic_R1.fastq.gz,pool/hic_R2.fastq.gz,"DpnII,HinfI"\n'
    )
    return root


def test_a_flat_set_names_each_file_by_its_set_and_its_path(benchmark_set, tmp_path):
    flatten = script("flatten")
    written = flatten.flatten(benchmark_set, tmp_path / "flat")
    names = [path.name for path in written]
    assert names == [
        "easy-ont-Scer.fastq.gz",
        "easy-pool-hic_R1.fastq.gz",
        "easy-pool-hic_R2.fastq.gz",
        "easy.species.csv",
        "easy.libraries.csv",
    ]
    flat = tmp_path / "flat"
    assert (flat / "easy-pool-hic_R2.fastq.gz").read_text() == "pool/hic_R2.fastq.gz"
    with (flat / "easy.libraries.csv").open(newline="") as handle:
        (row,) = list(csv.DictReader(handle))
    # Its paths stay relative, the other columns as they were.
    assert (row["fastq_1"], row["fastq_2"]) == (
        "easy-pool-hic_R1.fastq.gz",
        "easy-pool-hic_R2.fastq.gz",
    )
    assert row["enzymes"] == "DpnII,HinfI"
    species = (flat / "easy.species.csv").read_text().splitlines()
    assert species == ["species,pool,ont,ploidy", "Scer,bench,easy-ont-Scer.fastq.gz,1"]


def test_a_flat_set_takes_its_name_and_refuses_a_path_not_its_own(
    benchmark_set, tmp_path
):
    flatten = script("flatten")
    written = flatten.flatten(benchmark_set, tmp_path / "flat", name="medium")
    assert written[-1].name == "medium.libraries.csv"
    sheet = benchmark_set / "species.csv"
    sheet.write_text("species,pool,ont\nScer,bench,/data/Scer.fastq.gz\n")
    with pytest.raises(ValueError, match="is not relative"):
        flatten.flatten(benchmark_set, tmp_path / "again")


def test_flatten_main(benchmark_set, tmp_path, monkeypatch, capsys):
    flatten = script("flatten")
    monkeypatch.setattr(
        sys, "argv", ["flatten.py", str(benchmark_set), str(tmp_path / "out")]
    )
    assert flatten.main() == 0
    assert capsys.readouterr().out.strip().endswith("easy.libraries.csv")


TRACE_HEADER = "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tpeak_vmem\trchar\twchar\n"


def trace_row(task, hash_, name, status, submit, duration, realtime, cpu, rss):
    return f"{task}\t{hash_}\t{task}\t{name}\t{status}\t0\t{submit}\t{duration}\t{realtime}\t{cpu}\t{rss}\t-\t-\t-\n"


def test_a_runs_time_and_memory_from_its_traces(tmp_path):
    timing = script("timing")
    first = tmp_path / "execution_trace_1.txt"
    first.write_text(
        TRACE_HEADER
        + trace_row(
            1,
            "ab/123",
            "PLEXEMBLER:CONTIGS:FLYE (Scer)",
            "COMPLETED",
            "2026-12-02 10:00:00.000",
            "1h 1m",
            "1h",
            "350.0%",
            "2.5 GB",
        )
        + trace_row(
            2,
            "cd/456",
            "PLEXEMBLER:CONTIGS:FLYE (Spar)",
            "COMPLETED",
            "2026-12-02 10:00:05.000",
            "31m",
            "30m",
            "100.0%",
            "512 MB",
        )
        + trace_row(
            3,
            "ef/789",
            "PLEXEMBLER:POLISH:MEDAKA (Scer)",
            "FAILED",
            "2026-12-02 11:01:00.000",
            "10m",
            "9m",
            "100.0%",
            "1 GB",
        )
    )
    # A resumed run: its first run's task, CACHED, and its retry, once.
    second = tmp_path / "execution_trace_2.txt"
    second.write_text(
        TRACE_HEADER
        + trace_row(
            1,
            "ab/123",
            "PLEXEMBLER:CONTIGS:FLYE (Scer)",
            "CACHED",
            "2026-12-02 12:00:00.000",
            "-",
            "-",
            "-",
            "-",
        )
        + trace_row(
            4,
            "gh/012",
            "PLEXEMBLER:POLISH:MEDAKA (Scer)",
            "COMPLETED",
            "2026-12-02 12:00:00.000",
            "45.5s",
            "45.5s",
            "-",
            "120 MB",
        )
        + trace_row(
            4,
            "gh/012",
            "PLEXEMBLER:POLISH:MEDAKA (Scer)",
            "COMPLETED",
            "2026-12-02 12:00:00.000",
            "45.5s",
            "45.5s",
            "-",
            "120 MB",
        )
    )
    found = timing.read_trace([first, second])
    assert found.cached == 1
    flye, medaka = found.steps["FLYE"], found.steps["MEDAKA"]
    assert (flye.tasks, flye.hours, flye.longest_min) == (2, 1.5, 60.0)
    assert flye.cpu_hours == pytest.approx(3.5 + 0.5)
    assert flye.memory_gb == 2.5
    assert medaka.tasks == 1
    assert medaka.hours == pytest.approx(45.5 / 3600)
    assert medaka.cpu_hours == 0
    assert medaka.memory_gb == pytest.approx(120 / 1024)
    # From the first task's submission to the last one's end.
    assert found.wall_hours == pytest.approx(2 + 45.5 / 3600)

    table = tmp_path / "timing.tsv"
    timing.write_timing(found, table)
    rows = list(csv.DictReader(table.open(), delimiter="\t"))
    assert [row["step"] for row in rows] == ["FLYE", "MEDAKA", "run"]
    assert rows[0] == {
        "step": "FLYE",
        "tasks": "2",
        "hours": "1.500",
        "cpu_hours": "4.000",
        "longest_min": "60.0",
        "memory_gb": "2.50",
    }
    assert rows[-1]["hours"] == f"{2 + 45.5 / 3600:.3f}"


def test_a_duration_and_a_size_as_nextflow_writes_them():
    timing = script("timing")
    assert timing.seconds("1d 2h 3m 4s") == 86_400 + 7_200 + 180 + 4
    assert timing.seconds("120ms") == pytest.approx(0.12)
    assert timing.seconds("-") == timing.seconds("") == 0
    assert timing.gigabytes("1.5 TB") == 1536
    assert timing.gigabytes("-") == 0
    assert timing.cpus("350.0%") == 3.5
    assert timing.cpus("-") == timing.cpus("") == 0
    assert timing.step_of("PLEXEMBLER:ANNOTATION:BRAKER3 (Scer)") == "BRAKER3"


def test_timing_main(tmp_path, monkeypatch, capsys):
    timing = script("timing")
    trace = tmp_path / "execution_trace.txt"
    trace.write_text(
        TRACE_HEADER
        + trace_row(
            1,
            "ab/123",
            "PLEXEMBLER:MULTIQC",
            "COMPLETED",
            "2026-12-02 10:00:00.000",
            "1m",
            "1m",
            "100.0%",
            "1 GB",
        )
    )
    out = tmp_path / "timing.tsv"
    monkeypatch.setattr(sys, "argv", ["timing.py", str(trace), "-o", str(out)])
    assert timing.main() == 0
    assert "1 tasks in 1 steps" in capsys.readouterr().out
    assert out.read_text().splitlines()[1].startswith("MULTIQC\t1\t")


def test_the_page_reads_what_timing_and_the_checks_write():
    page = (BENCHMARKS / "benchmarks.qmd").read_text()
    for column in ("step", "hours", "memory_gb"):
        assert f'"{column}"' in page
    assert '"run"' in page
    assert 'glob("m*.json")' in page
    assert "timing.tsv" in page
    # evaluate.py's checks: each one's species, check, value and verdict.
    evaluate = (BENCHMARKS / "evaluate.py").read_text()
    assert 'f"m{milestone}.json"' in evaluate
    for key in ("species", "check", "value", "passed"):
        assert f'"{key}"' in page


def test_test_full_reads_the_benchmarks_data_release():
    """test_full's samplesheets are the easy set's, flat, in the release of the
    generator's version: a new generator publishes new sets there."""
    generator = (BENCHMARKS / "make_benchmark_data.py").read_text()
    version = re.search(r"^GENERATOR_VERSION = (\d+)", generator, re.MULTILINE)
    assert version
    config = (ROOT / "conf" / "test_full.config").read_text()
    urls = re.findall(r"'(https://[^']+)'", config)
    release = f"https://github.com/js2264/plexembler/releases/download/benchmark-data-v{version[1]}"
    assert urls == [f"{release}/easy.species.csv", f"{release}/easy.libraries.csv"]
