"""A pool's data, from fetch.py's raw/: each species' nanopore reads
(ont/<species>.fastq.gz) and the pooled libraries (<library>_R1/_R2.fastq.gz), whole
records only, as many as runs.tsv's take; the pool's samplesheets and params.yaml
beside them; provenance.tsv, what was taken from where. Into <data>/<pool>/.

    python3 -I prepare.py <pool> <data folder>

The downloads are prefixes of ENA's gzipped FASTQ files, cut mid-record: the partial
last record is left out. A run that falls more than 5 % short of its take is
reported; fetch.py --more 1.3 then fetches more of it. raw/ can go once the pool is
prepared and provenance.tsv reads right.
"""

import argparse
import csv
import gzip
import shutil
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent


def records(path: Path):
    """The whole FASTQ records of a gzipped file, which may end mid-record."""
    decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
    pending, tail = [], b""
    with path.open("rb") as handle:
        while chunk := handle.read(1 << 22):
            try:
                data = decompressor.decompress(chunk)
            except zlib.error:
                return  # the cut, inside a deflate block
            while decompressor.eof and decompressor.unused_data:  # gzip members
                rest = decompressor.unused_data
                decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
                data += decompressor.decompress(rest)
            lines = (tail + data).split(b"\n")
            tail = lines.pop()
            pending.extend(lines)
            whole = len(pending) // 4 * 4
            for i in range(0, whole, 4):
                record = pending[i : i + 4]
                if not record[0].startswith(b"@") or not record[2].startswith(b"+"):
                    raise ValueError(f"{path}: not a FASTQ record: {record[0][:60]!r}")
                if len(record[1]) != len(record[3]):
                    return  # the cut
                yield record
            pending = pending[whole:]


def name(record) -> bytes:
    return record[0].split()[0].split(b"/")[0]


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("pool")
    ap.add_argument("data", type=Path)
    ap.add_argument("--manifest", type=Path, default=HERE / "runs.tsv")
    a = ap.parse_args()
    with a.manifest.open() as handle:
        rows = [
            r for r in csv.DictReader(handle, delimiter="\t") if r["pool"] == a.pool
        ]
    if not rows:
        sys.exit(f"{a.pool}: no such pool in {a.manifest}")
    out = a.data / a.pool
    raw = out / "raw"
    (out / "ont").mkdir(parents=True, exist_ok=True)
    taken, short = [], []

    species = sorted({r["species_id"] for r in rows})
    for sid in species:
        with gzip.open(out / "ont" / f"{sid}.fastq.gz", "wb", compresslevel=1) as sink:
            for r in [r for r in rows if r["species_id"] == sid and r["kind"] == "ont"]:
                want, reads, bases = int(r["take"]), 0, 0
                for record in records(raw / f"{r['run']}_1.fastq.gz"):
                    sink.write(b"\n".join(record) + b"\n")
                    reads, bases = reads + 1, bases + len(record[1])
                    if bases >= want:
                        break
                taken.append([sid, "ont", "ont", r["run"], reads, bases, want])
                if bases < 0.95 * want:
                    short.append(f"{sid} {r['run']}: {bases:,} of {want:,} bases")
                print(
                    f"{sid} ont {r['run']}: {reads:,} reads, {bases:,} bases",
                    flush=True,
                )

    for library in sorted({r["library"] for r in rows if r["kind"] != "ont"}):
        with (
            gzip.open(out / f"{library}_R1.fastq.gz", "wb", compresslevel=1) as out1,
            gzip.open(out / f"{library}_R2.fastq.gz", "wb", compresslevel=1) as out2,
        ):
            for r in [r for r in rows if r["library"] == library]:
                want, pairs, bases = int(r["take"]), 0, 0
                mates = zip(
                    records(raw / f"{r['run']}_1.fastq.gz"),
                    records(raw / f"{r['run']}_2.fastq.gz"),
                    strict=False,
                )
                for first, second in mates:
                    if name(first) != name(second):
                        raise ValueError(
                            f"{r['run']}: pair {pairs + 1} is not one pair"
                        )
                    out1.write(b"\n".join(first) + b"\n")
                    out2.write(b"\n".join(second) + b"\n")
                    pairs, bases = pairs + 1, bases + len(first[1]) + len(second[1])
                    if pairs >= want:
                        break
                taken.append(
                    [r["species_id"], r["kind"], library, r["run"], pairs, bases, want]
                )
                if pairs < 0.95 * want:
                    short.append(
                        f"{r['species_id']} {library} {r['run']}: {pairs:,} of {want:,} pairs"
                    )
                print(
                    f"{r['species_id']} {library} {r['run']}: {pairs:,} pairs, {bases:,} bases",
                    flush=True,
                )

    for f in ("species.csv", "libraries.csv", "params.yaml"):
        shutil.copy(HERE / "pools" / a.pool / f, out / f)
    with (out / "provenance.tsv").open("w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t")
        w.writerow(
            ["species", "kind", "library", "run", "reads_or_pairs", "bases", "wanted"]
        )
        w.writerows(taken)
    if short:
        print(
            "\nShort of their take (fetch.py --more 1.3, then prepare.py again):\n  "
            + "\n  ".join(short)
        )
    print(f"\n{out}: ready. Run plexembler from it (run_pool.sh does).")


if __name__ == "__main__":
    main()
