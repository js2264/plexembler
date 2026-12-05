"""Give pooled Hi-C pairs of species made apart the pairs between species that
one library of the pooled cells would hold.

A real pool's Hi-C libraries of each species were made apart (docs/real-runs.md):
no pair joins two species, where one library of the pooled cells would hold
some, ligated at random between fragments of two cells. This swaps the second
mates of a share of the pairs (``--share``), each between two pairs of two
species, so that each of those pairs joins two species: a fragment of one, its
mate of the other. A pair's species is its run's, from the read's name
(``--species NAME=ACCESSION``, ENA's names begin with the run's accession).
The swapped pairs take their first mate's name.

    python3 -I mix_hic.py --r1 pool/hic_R1.fastq.gz --r2 pool/hic_R2.fastq.gz \\
        --species Spom=SRR12692583 --species Scer=SRR5077811 --share 0.02 \\
        --out hic_mixed
"""

from __future__ import annotations

import argparse
import gzip
import random
import subprocess
from pathlib import Path


def fastq(path: Path):
    with gzip.open(path, "rb") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            yield header, handle.readline(), handle.readline(), handle.readline()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--r1", type=Path, required=True)
    parser.add_argument("--r2", type=Path, required=True)
    parser.add_argument(
        "--species", action="append", required=True, metavar="NAME=ACCESSION"
    )
    parser.add_argument(
        "--share",
        type=float,
        required=True,
        help="The share of pairs between two species.",
    )
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    accessions = dict(value.split("=", 1)[::-1] for value in args.species)

    def species_of(header: bytes) -> str:
        run = header[1:].split(b".", 1)[0].decode()
        if run not in accessions:
            raise SystemExit(f"{header[:40]!r}: no --species for run {run}")
        return accessions[run]

    # The pairs of each species, by their index in the files.
    by_species: dict[str, list[int]] = {}
    total = 0
    for index, (header, *_rest) in enumerate(fastq(args.r1)):
        by_species.setdefault(species_of(header), []).append(index)
        total += 1
    rng = random.Random(args.seed)
    chosen = rng.sample(range(total), round(args.share * total))
    species_at = {}
    for name, indices in by_species.items():
        for index in indices:
            species_at[index] = name
    groups: dict[str, list[int]] = {}
    for index in chosen:
        groups.setdefault(species_at[index], []).append(index)
    # Each swap: a pair of the largest group left with one of the next largest.
    partner: dict[int, int] = {}
    while True:
        filled = sorted((g for g in groups.values() if g), key=len, reverse=True)
        if len(filled) < 2:
            break
        a, b = filled[0].pop(), filled[1].pop()
        partner[a], partner[b] = b, a

    # The second mates that move: held, then written at their partners' places.
    moving: dict[int, tuple[bytes, bytes, bytes, bytes]] = {}
    for index, record in enumerate(fastq(args.r2)):
        if index in partner:
            moving[index] = record
    args.out.mkdir(parents=True, exist_ok=True)
    outputs = []
    for name in ("hic_R1.fastq.gz", "hic_R2.fastq.gz"):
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
    swapped = 0
    for index, (first, second) in enumerate(
        zip(fastq(args.r1), fastq(args.r2), strict=True)
    ):
        out1.write(b"".join(first))
        if index in partner:
            _header, sequence, plus, quality = moving[partner[index]]
            # The first mate's name, as the second mate's: the pair stays one pair.
            name = first[0].split(maxsplit=1)[0]
            out2.write(name + b" swapped\n" + sequence + plus + quality)
            swapped += 1
        else:
            out2.write(b"".join(second))
    for raw, process in outputs:
        assert process.stdin is not None
        process.stdin.close()
        if process.wait():
            raise SystemExit("pigz failed")
        raw.close()
    with (args.out / "mix_hic.tsv").open("w") as handle:
        handle.write("species\tpairs\tpairs_between_species\n")
        for name, indices in sorted(by_species.items()):
            handle.write(
                f"{name}\t{len(indices)}\t{sum(1 for i in indices if i in partner)}\n"
            )
    print((args.out / "mix_hic.tsv").read_text(), end="")
    print(
        f"{swapped:,} of {total:,} pairs between two species ({100 * swapped / total:.2f} %)"
    )


if __name__ == "__main__":
    main()
