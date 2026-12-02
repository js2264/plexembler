"""A run's time and memory, step by step, from Nextflow's trace.

    python benchmarks/timing.py results/pipeline_info/execution_trace_*.txt -o timing.tsv

Each step, by its process's own name (FLYE, MEDAKA, ...: an alias's, its
subworkflow left out): its tasks, their time in all and their CPU time, in
hours, the longest of them, in minutes, and the most memory one of them used,
in GB. A task the run took from its cache (``CACHED``), or that failed and was
retried, is left out: its time is another run's, or wasted. The run's own
time is from its first task's submission to its last task's end; the
benchmarks page (benchmarks.qmd) reads both.

Standard library only: it runs on the workflow's runner as it is.
"""

from __future__ import annotations

import argparse
import csv
import re
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from pathlib import Path

#: A duration as Nextflow writes it: "1h 2m 3s", "45.3s", "120ms".
PART = re.compile(r"(\d+(?:\.\d+)?)(ms|s|m|h|d)")
SECONDS = {"ms": 0.001, "s": 1, "m": 60, "h": 3_600, "d": 86_400}
#: A size as Nextflow writes it: "1.2 GB", "247.7 MB", "512 KB", "12 B".
SIZE = re.compile(r"(\d+(?:\.\d+)?)\s*(B|KB|MB|GB|TB)")
BYTES = {"B": 1, "KB": 1024, "MB": 1024**2, "GB": 1024**3, "TB": 1024**4}


def seconds(text: str) -> float:
    """A duration, in seconds; 0 for '-' or empty."""
    return sum(float(n) * SECONDS[unit] for n, unit in PART.findall(text or ""))


def gigabytes(text: str) -> float:
    """A size, in GB; 0 for '-' or empty."""
    found = SIZE.search(text or "")
    return float(found[1]) * BYTES[found[2]] / BYTES["GB"] if found else 0.0


def cpus(text: str) -> float:
    """A task's CPUs in use, on average, from its '%cpu' ("350.0%" is 3.5); 0
    for '-' or empty."""
    found = re.match(r"\s*(\d+(?:\.\d+)?)%", text or "")
    return float(found[1]) / 100 if found else 0.0


def step_of(name: str) -> str:
    """A task's step: its process's own name, its subworkflows and its tag
    left out ('PLEXEMBLER:CONTIGS:FLYE (Scer)' is FLYE)."""
    return name.split(" (")[0].split(":")[-1]


@dataclass
class Step:
    """A step's tasks, as the run ran them."""

    name: str
    tasks: int = 0
    hours: float = 0.0
    cpu_hours: float = 0.0
    longest_min: float = 0.0
    memory_gb: float = 0.0


@dataclass
class Timing:
    """A run's steps and its own time."""

    steps: dict[str, Step] = field(default_factory=dict)
    wall_hours: float = 0.0
    cached: int = 0


def read_trace(paths: list[Path]) -> Timing:
    """The steps of a run, from its traces (a resumed run has one per launch):
    each completed task once, by its hash."""
    timing = Timing()
    seen: set[str] = set()
    starts, ends = [], []
    for path in paths:
        with path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("status") == "CACHED":
                    timing.cached += 1
                    continue
                if row.get("status") != "COMPLETED" or row.get("hash") in seen:
                    continue
                seen.add(row.get("hash", ""))
                run = seconds(row.get("realtime", ""))
                step = timing.steps.setdefault(
                    step_of(row["name"]), Step(step_of(row["name"]))
                )
                step.tasks += 1
                step.hours += run / 3_600
                step.cpu_hours += run * cpus(row.get("%cpu", "")) / 3_600
                step.longest_min = max(step.longest_min, run / 60)
                step.memory_gb = max(step.memory_gb, gigabytes(row.get("peak_rss", "")))
                submitted = datetime.strptime(row["submit"], "%Y-%m-%d %H:%M:%S.%f")
                starts.append(submitted)
                ends.append(
                    submitted + timedelta(seconds=seconds(row.get("duration", "")))
                )
    if starts:
        timing.wall_hours = (max(ends) - min(starts)).total_seconds() / 3_600
    return timing


def write_timing(timing: Timing, path: Path) -> None:
    """The steps, the longest in all first, and the run's own time last."""
    with path.open("w", encoding="utf-8") as sink:
        sink.write("step\ttasks\thours\tcpu_hours\tlongest_min\tmemory_gb\n")
        for step in sorted(timing.steps.values(), key=lambda s: -s.hours):
            sink.write(
                f"{step.name}\t{step.tasks}\t{step.hours:.3f}\t{step.cpu_hours:.3f}\t"
                f"{step.longest_min:.1f}\t{step.memory_gb:.2f}\n"
            )
        sink.write(f"run\tNA\t{timing.wall_hours:.3f}\tNA\tNA\tNA\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("traces", type=Path, nargs="+", help="Nextflow's traces")
    parser.add_argument("-o", "--output", type=Path, required=True)
    arguments = parser.parse_args()
    timing = read_trace(arguments.traces)
    write_timing(timing, arguments.output)
    print(
        f"{sum(s.tasks for s in timing.steps.values())} tasks in "
        f"{len(timing.steps)} steps, {timing.wall_hours:.2f} h; "
        f"{timing.cached} from the cache, left out"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
