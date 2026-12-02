"""Each species' scaffolding in a run of the real pool, as Markdown.

Reads the pipeline's results (--outdir results) as far as the run got, and
writes, for each species:

- the scaffolding's candidates and the one kept, with why
  (`genome/<species>.scaffold.selection.tsv`);
- the joins of YaHS's scaffolds, each scored by its Hi-C pairs and by its
  contigs' telomeres (`candidates/scaffold/junctions/<species>.junctions.tsv`),
  and the cuts made of them, which the genome's log lists;
- the genome's chromosomes and organelles, each with its telomeres
  (`genome/<species>.names.tsv`, `genome/qc/telomeres/<species>.telomeres.tsv`:
  a G-rich tract followed by a C-rich one inside a sequence is two chromosome
  ends joined, its `fusions`), and its unplaced sequences counted;
- the verdicts of the genome's own joins
  (`genome/qc/junctions/<species>.junctions.tsv`).

A table the run did not write is said so. real-pool.yml runs it whatever the
pipeline's outcome, into its log and its summary: a run stopped at its time
limit has finished its genomes by then (docs/real-runs.md).

    python3 -I scaffolding.py results >> "$GITHUB_STEP_SUMMARY"
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

#: A line of a plexembler log, after its header: its time, level and message.
LOG_LINE = re.compile(r"^\S+ :: (INFO|WARNING|ERROR) :: (.*)$")


def read_tsv(path: Path) -> list[dict[str, str]]:
    """A tab-separated table with a header, as rows."""
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def table(rows: list[dict[str, str]], columns: list[str]) -> list[str]:
    """Rows as a Markdown table, of the given columns."""

    def cell(value: str | None) -> str:
        return (value or "").replace("|", "\\|")

    lines = ["| " + " | ".join(columns) + " |", "|" + "---|" * len(columns)]
    lines += [
        "| " + " | ".join(cell(row.get(c)) for c in columns) + " |" for row in rows
    ]
    return lines


def missing(path: Path, results: Path) -> list[str]:
    return [f"`{path.relative_to(results)}`: not written.", ""]


def log_messages(folder: Path) -> list[str]:
    """The messages of the plexembler logs in a folder, without their times."""
    messages = []
    for log in sorted(folder.glob("*.plexembler_*.log")):
        for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
            found = LOG_LINE.match(line)
            if found and not found.group(2).startswith("Done after"):
                level, message = found.groups()
                messages.append(message if level == "INFO" else f"{level}: {message}")
    return messages


def species_section(folder: Path, results: Path) -> list[str]:
    """One species' scaffolding: its candidates, YaHS's joins, its genome."""
    species = folder.name
    genome = folder / "genome"
    lines = [f"### {species}", ""]

    selection = genome / f"{species}.scaffold.selection.tsv"
    lines += ["**The scaffolding's candidates, and the one kept:**", ""]
    if selection.is_file():
        rows = read_tsv(selection)
        lines += [*table(rows, list(rows[0]) if rows else ["candidate"]), ""]
    else:
        lines += missing(selection, results)

    joins = (
        folder / "candidates" / "scaffold" / "junctions" / f"{species}.junctions.tsv"
    )
    if joins.is_file():
        rows = read_tsv(joins)
        verdicts = Counter(row.get("verdict", "") for row in rows)
        counted = ", ".join(f"{n} {verdict}" for verdict, n in sorted(verdicts.items()))
        lines += [
            f"**YaHS's joins:** {len(rows)}{': ' + counted if rows else ''};"
            " the unsupported ones are cut.",
            "",
        ]
        if rows:
            lines += [*table(rows, list(rows[0])), ""]
    else:
        lines += ["**YaHS's joins:**", "", *missing(joins, results)]

    messages = log_messages(genome)
    if messages:
        lines += ["**The genome's log:**", ""]
        lines += [f"- {message}" for message in messages] + [""]

    names = genome / f"{species}.names.tsv"
    telomeres = genome / "qc" / "telomeres" / f"{species}.telomeres.tsv"
    lines += ["**The genome's chromosomes and organelles, and their telomeres:**", ""]
    if names.is_file():
        found = (
            {row["sequence"]: row for row in read_tsv(telomeres)}
            if telomeres.is_file()
            else {}
        )
        named = read_tsv(names)
        placed = [row for row in named if row.get("role") != "unplaced"]
        unplaced = [row for row in named if row.get("role") == "unplaced"]
        columns = ["name", "original_name", "length_bp", "role"]
        extra = ["left_bp", "right_bp", "telomeres", "internal", "fusions"]
        if found:
            columns += extra
            placed = [{**row, **found.get(row["name"], {})} for row in placed]
        lines += [*table(placed, columns), ""]
        if unplaced:
            length = sum(int(row.get("length_bp") or 0) for row in unplaced)
            lines += [f"And {len(unplaced)} unplaced sequences, {length:,} bp.", ""]
        if not found:
            lines += missing(telomeres, results)
    else:
        lines += missing(names, results)

    final = genome / "qc" / "junctions" / f"{species}.junctions.tsv"
    if final.is_file():
        verdicts = Counter(row.get("verdict", "") for row in read_tsv(final))
        counted = ", ".join(f"{n} {verdict}" for verdict, n in sorted(verdicts.items()))
        lines += [f"**The genome's joins:** {counted or 'none'}.", ""]
    return lines


def report(results: Path) -> str:
    """Every species' scaffolding, as Markdown."""
    lines = ["## Each genome's scaffolding", ""]
    folders = sorted(p for p in (results / "species").glob("*") if p.is_dir())
    if not folders:
        lines += [
            f"No species' results in `{results}`: the run stopped before them.",
            "",
        ]
    for folder in folders:
        lines += species_section(folder, results)
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results", type=Path, help="the pipeline's --outdir")
    args = parser.parse_args()
    sys.stdout.write(report(args.results))
    return 0


if __name__ == "__main__":
    sys.exit(main())
