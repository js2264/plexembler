"""A benchmark set, flat: each file its samplesheets name under a name of its
own, and its samplesheets naming them so, for a release's assets.

A release's assets have no folders: ``<set>-<path, its / a ->`` names each
file, and ``<set>.species.csv`` and ``<set>.libraries.csv`` its samplesheets,
whose paths stay relative. The pipeline reads a relative path from its
samplesheet's folder, a URL's included: ``conf/test_full.config`` runs the
easy set from its release so (``benchmarks.yml`` publishes them with the set).

    python benchmarks/flatten.py benchmarks/data/easy flat/

Standard library only: it runs on the workflow's runner as it is.
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
from pathlib import Path

#: Each samplesheet's columns that name files.
COLUMNS = {"species.csv": ("ont",), "libraries.csv": ("fastq_1", "fastq_2")}


def flat_name(name: str, path: str) -> str:
    """A file's name among the release's assets: its set's, then its path."""
    return f"{name}-{path.replace('/', '-')}"


def flatten(set_dir: Path, outdir: Path, name: str | None = None) -> list[Path]:
    """The set's files, each linked (copied across file systems) in outdir
    under its flat name, and its samplesheets naming them so. Returns what
    it wrote, the samplesheets last."""
    name = name or set_dir.name
    outdir.mkdir(parents=True, exist_ok=True)
    files, sheets = [], []
    for sheet, columns in COLUMNS.items():
        with (set_dir / sheet).open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = list(reader.fieldnames or [])
            rows = list(reader)
        for row in rows:
            for column in columns:
                value = row.get(column) or ""
                if not value:
                    continue
                if "://" in value or value.startswith("/"):
                    raise ValueError(f"{set_dir / sheet}: {value} is not relative")
                target = outdir / flat_name(name, value)
                if not target.exists():
                    try:
                        os.link(set_dir / value, target)
                    except OSError:
                        shutil.copyfile(set_dir / value, target)
                    files.append(target)
                row[column] = target.name
        path = outdir / f"{name}.{sheet}"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        sheets.append(path)
    return files + sheets


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "set", type=Path, help="the set's folder (benchmarks/data/easy)"
    )
    parser.add_argument("outdir", type=Path, help="where its flat files go")
    parser.add_argument("--name", help="the set's name; its folder's by default")
    arguments = parser.parse_args()
    for path in flatten(arguments.set, arguments.outdir, arguments.name):
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
