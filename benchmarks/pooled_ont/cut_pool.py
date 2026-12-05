"""The real pool's short-read libraries cut to a share of their pairs, each
species' first ones, for a run that must fit a smaller disk.

prepare.py pools each library as each species' run's first pairs, one species
after the other; this keeps the first ``--share`` of each species' pairs of
each library (a read's species is its run's, from its name), and writes the
libraries' samplesheet beside them.

    python3 -I cut_pool.py --pool data/pool --share 0.5 --out data/pool_half
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import shutil
import subprocess
from pathlib import Path


def fastq(path: Path):
    with gzip.open(path, "rb") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            yield header, handle.readline(), handle.readline(), handle.readline()


def run_of(header: bytes) -> str:
    return header[1:].split(b".", 1)[0].decode()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--pool", type=Path, required=True, help="prepare.py's pool/")
    parser.add_argument("--share", type=float, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.pool / "libraries.csv").open(newline="") as handle:
        libraries = list(csv.DictReader(handle))
    rows = []
    for library in libraries:
        one, two = (args.pool / library["fastq_1"], args.pool / library["fastq_2"])
        # Each run's pairs, counted first, then each run's first share of them kept.
        totals = collections.Counter(run_of(record[0]) for record in fastq(one))
        keep = {run: round(args.share * n) for run, n in totals.items()}
        kept = collections.Counter()
        outputs = []
        for name in (library["fastq_1"], library["fastq_2"]):
            raw = (args.out / name).open("wb")
            outputs.append(
                (
                    raw,
                    subprocess.Popen(
                        ["pigz", "-p", "4", "-c"], stdin=subprocess.PIPE, stdout=raw
                    ),
                )
            )
        out1, out2 = outputs[0][1].stdin, outputs[1][1].stdin
        assert out1 is not None and out2 is not None
        for first, second in zip(fastq(one), fastq(two), strict=True):
            run = run_of(first[0])
            if kept[run] < keep[run]:
                kept[run] += 1
                out1.write(b"".join(first))
                out2.write(b"".join(second))
        for raw, process in outputs:
            assert process.stdin is not None
            process.stdin.close()
            if process.wait():
                raise SystemExit("pigz failed")
            raw.close()
        for run in sorted(kept):
            rows.append([library["library"], run, totals[run], kept[run]])
            print(
                f"{library['library']} {run}: {kept[run]:,} of {totals[run]:,} pairs",
                flush=True,
            )
    shutil.copy(args.pool / "libraries.csv", args.out / "libraries.csv")
    with (args.out / "cut.tsv").open("w") as handle:
        handle.write("library\trun\tpairs\tkept\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
