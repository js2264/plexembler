"""Pool species' nanopore reads as one pooled run would hold them, and keep each
species' share apart, for the per-species route on the same reads.

Each species' reads are filtered as plexembler's ONT_READS filters them
(chopper: 1 kb or longer, a mean quality of 10 for R10 reads, 7 for R9), then
drawn at random, read by read, to the species' target depth (``--depth``, of
``--genome-size``): the pooled run's uneven shares. A read's species is its
file's (``--species NAME=FILE[,FILE]``), or, for Badread's reads
(``--origin badread``), the species its name gives (``Scer_chrI,+strand,...``),
so that a run's bleed-through is given back to its own species.

``--chimeras F`` joins two molecules of two species into one read for a share F
of the pool's reads, as one library of the pooled DNA can (two molecules ligated
together, or read one after the other as one): the pool has the chimera in place
of its two reads, and the species' own files have both reads, as a run of each
species apart would. A chimera's species is that of the most of its bases.

Writes, in ``--out``:

- ``pool.fastq.gz``: every species' reads drawn, in an order drawn from the seed;
- ``species/<species>.fastq.gz``: the same reads, a species each (the truth);
- ``mix.tsv``: each species' reads and bases, before and after the draw, and its
  depth;
- ``origin.tsv.gz``: each read's name and species;
- ``chimeras.tsv``, with ``--chimeras``: each chimera, and its two reads.

    python3 -I mix_reads.py --out mixes/A --species Scer=ont/Scer.fastq.gz \
        --species Spar=ont/Spar.fastq.gz --origin badread --depth Scer=50 \
        --depth Spar=25 --genome-size Scer=920566 --genome-size Spar=978666
"""

from __future__ import annotations

import argparse
import gzip
import math
import random
import subprocess
from pathlib import Path

#: chopper's thresholds in plexembler (conf/modules.config): the minimum length,
#: and the mean quality by chemistry.
MIN_LENGTH = 1000
MIN_QUALITY = {"r9": 7.0, "r10": 10.0}
#: Phred to error probability, for every quality character.
ERROR = [10 ** (-(q - 33) / 10) for q in range(128)]


def fastq(path: Path):
    """The records of a gzipped FASTQ: (header, sequence, quality)."""
    with gzip.open(path, "rt") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().rstrip("\n")
            handle.readline()
            quality = handle.readline().rstrip("\n")
            yield header.rstrip("\n"), sequence, quality


def mean_quality(quality: str) -> float:
    """The read's mean quality as chopper computes it: from the mean error
    probability, not the mean Phred score."""
    if not quality:
        return 0.0
    mean_error = sum(ERROR[ord(c)] for c in quality) / len(quality)
    return -10 * math.log10(mean_error)


def badread_species(header: str) -> str | None:
    """The species of a Badread read, from its reference's name
    (``Scer_chrI,+strand,...``); None for junk and random reads."""
    fields = header.split(maxsplit=1)
    if len(fields) < 2:
        return None
    source = fields[1].split(",", 1)[0]
    if source.startswith(("junk_seq", "random_seq")) or "_" not in source:
        return None
    return source.split("_", 1)[0]


def make_chimeras(pooled: list, share: float, rng: random.Random) -> list:
    """Chimeras of two species' reads, ``share`` of the pool's reads: two
    reads drawn from the pool, of two species, joined end to end in the order
    drawn. Each is (its species, the indices of its two reads in ``pooled``,
    its record); its species is that of the most of its bases."""
    wanted = round(share * len(pooled))
    by_species: dict[str, list[int]] = {}
    for index, (name, _record) in enumerate(pooled):
        by_species.setdefault(name, []).append(index)
    if len(by_species) < 2:
        return []
    for indices in by_species.values():
        rng.shuffle(indices)
    out = []
    names = list(by_species)
    while len(out) < wanted:
        # Two molecules of the pool, of two species, each as likely as its share of the reads.
        weights = [len(by_species[n]) for n in names]
        if sum(1 for w in weights if w) < 2:
            break
        first = rng.choices(names, weights)[0]
        others = [n for n in names if n != first]
        second = rng.choices(others, [len(by_species[n]) for n in others])[0]
        if not by_species[second]:
            continue
        i, j = by_species[first].pop(), by_species[second].pop()
        (name_i, (head_i, seq_i, qual_i)), (name_j, (head_j, seq_j, qual_j)) = (
            pooled[i],
            pooled[j],
        )
        read_id = f"chimera-{head_i[1:].split()[0]}-{head_j[1:].split()[0]}"
        species = name_i if len(seq_i) >= len(seq_j) else name_j
        out.append(
            (
                species,
                (i, j),
                (f"@{read_id} {name_i}+{name_j}", seq_i + seq_j, qual_i + qual_j),
            )
        )
    return out


def pairs(values: list[str], what: str) -> dict[str, str]:
    out = {}
    for value in values:
        name, _, rest = value.partition("=")
        if not rest:
            raise SystemExit(f"{what}: NAME=VALUE expected, not {value!r}")
        out[name] = rest
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--species", action="append", required=True, metavar="NAME=FILE[,FILE]"
    )
    parser.add_argument("--depth", action="append", required=True, metavar="NAME=X")
    parser.add_argument(
        "--genome-size", action="append", required=True, metavar="NAME=BP"
    )
    parser.add_argument(
        "--chemistry", action="append", default=[], metavar="NAME=r9|r10"
    )
    parser.add_argument("--origin", choices=("file", "badread"), default="file")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument(
        "--no-filter", action="store_true", help="Keep every read (no chopper filter)."
    )
    parser.add_argument(
        "--chimeras", type=float, default=0.0, metavar="F",
        help="The share of the pool's reads that are two species' molecules joined (0.01: 1 %%).",
    )  # fmt: skip
    args = parser.parse_args()

    files = {
        name: [Path(p) for p in value.split(",")]
        for name, value in pairs(args.species, "--species").items()
    }
    depth = {name: float(v) for name, v in pairs(args.depth, "--depth").items()}
    size = {
        name: int(v) for name, v in pairs(args.genome_size, "--genome-size").items()
    }
    chemistry = pairs(args.chemistry, "--chemistry")
    names = list(files)

    # Every read, by species, filtered.
    # A read in two files (the benchmark's bleed-through copies another species'
    # reads, names and all) is kept once.
    reads: dict[str, list[tuple[str, str, str]]] = {name: [] for name in names}
    seen = {name: [0, 0] for name in names}
    ids: set[str] = set()
    for name, paths in files.items():
        for path in paths:
            for header, sequence, quality in fastq(path):
                # Badread's junk and random reads name no reference: their file's species,
                # as a run's own junk.
                species = (
                    (badread_species(header) or name)
                    if args.origin == "badread"
                    else name
                )
                if species not in reads:
                    continue
                read_id = header[1:].split(maxsplit=1)[0]
                if read_id in ids:
                    continue
                ids.add(read_id)
                seen[species][0] += 1
                seen[species][1] += len(sequence)
                if not args.no_filter:
                    minimum = MIN_QUALITY[chemistry.get(species, "r10")]
                    if len(sequence) < MIN_LENGTH or mean_quality(quality) < minimum:
                        continue
                reads[species].append((header, sequence, quality))

    rng = random.Random(args.seed)
    drawn: dict[str, list[tuple[str, str, str]]] = {}
    rows = []
    for name in names:
        pool = reads[name]
        target = depth[name] * size[name]
        order = list(range(len(pool)))
        rng.shuffle(order)
        kept, bases = [], 0
        for index in order:
            if bases >= target:
                break
            kept.append(pool[index])
            bases += len(pool[index][1])
        drawn[name] = kept
        filtered_bases = sum(len(r[1]) for r in pool)
        rows.append(
            [name, seen[name][0], seen[name][1], len(pool), filtered_bases, len(kept), bases,
             f"{bases / size[name]:.1f}", f"{depth[name]:g}"]
        )  # fmt: skip
        if bases < target:
            print(f"{name}: {bases / size[name]:.1f}x drawn, short of {depth[name]:g}x")

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "species").mkdir(exist_ok=True)

    def write(path: Path, records) -> None:
        with path.open("wb") as raw:
            pigz = subprocess.Popen(
                ["pigz", "-p", "4", "-c"], stdin=subprocess.PIPE, stdout=raw
            )
            assert pigz.stdin is not None
            for header, sequence, quality in records:
                pigz.stdin.write(f"{header}\n{sequence}\n+\n{quality}\n".encode())
            pigz.stdin.close()
            if pigz.wait():
                raise SystemExit(f"pigz failed on {path}")

    for name in names:
        write(args.out / "species" / f"{name}.fastq.gz", drawn[name])
    pooled = [(name, record) for name in names for record in drawn[name]]
    rng.shuffle(pooled)
    chimeras = make_chimeras(pooled, args.chimeras, rng) if args.chimeras > 0 else []
    if chimeras:
        joined = {i for _, pair, _ in chimeras for i in pair}
        rows_out = []
        for name, (i, j), record in chimeras:
            first, second = pooled[i], pooled[j]
            rows_out.append([record[0][1:].split()[0], name,
                             first[1][0][1:].split()[0], first[0], len(first[1][1]),
                             second[1][0][1:].split()[0], second[0], len(second[1][1])])  # fmt: skip
        pooled = [entry for i, entry in enumerate(pooled) if i not in joined]
        pooled += [(name, record) for name, _, record in chimeras]
        rng.shuffle(pooled)
        with (args.out / "chimeras.tsv").open("w") as handle:
            handle.write(
                "read\tspecies\tfirst\tfirst_species\tfirst_bases\tsecond\tsecond_species\tsecond_bases\n"
            )
            for row in rows_out:
                handle.write("\t".join(str(x) for x in row) + "\n")
        for row in rows:
            row.append(sum(1 for c in chimeras if c[0] == row[0]))
    write(args.out / "pool.fastq.gz", (record for _, record in pooled))
    with gzip.open(args.out / "origin.tsv.gz", "wt") as handle:
        for name, record in pooled:
            handle.write(f"{record[0][1:].split()[0]}\t{name}\n")
    header = ["species", "reads", "bases", "reads_filtered", "bases_filtered", "reads_drawn", "bases_drawn",
              "depth_drawn", "depth_target"]  # fmt: skip
    if chimeras:
        header.append(
            "chimeras"
        )  # the pool's chimeras of which the species has the most bases
    with (args.out / "mix.tsv").open("w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")
    print((args.out / "mix.tsv").read_text(), end="")


if __name__ == "__main__":
    main()
