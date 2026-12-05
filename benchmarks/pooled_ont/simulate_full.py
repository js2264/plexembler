"""Whole genomes of S. cerevisiae S288C (R64) and S. pombe 972 (ASM294v3):
each species' nanopore reads and their pooled Hi-C pairs, simulated as the
benchmark's sets simulate them (benchmarks/make_benchmark_data.py), without
its planted repeats: the references' own.

- Nanopore reads: Badread 0.4.1, R10.4.1's models (``nanopore2023``), each
  species apart, its mitochondrion circular and MITO_COPIES times as deep; in
  ``--chunks`` processes a species, each a share of the depth from its own seed.
- Hi-C: DpnII, each pair two restriction fragments' ends ligated, read through
  the junction when the molecule is short; contacts decaying as 1/s; of those
  between chromosomes, HIC_RABL near both centromeres (the Rabl configuration);
  random ligations a partner from anywhere in the pool, by abundance. Unlike the
  benchmark's, the mitochondria have Hi-C pairs, by their share of the DNA: their
  contacts within themselves, or a random ligation's.

Writes ``<out>/references/<species>.fa`` (the truth), ``<out>/ont/<species>.fastq.gz``
and ``<out>/pool/hic_R{1,2}.fastq.gz``, each read named after where it comes
from. Needs badread and pigz on PATH.

    python3 -I simulate_full.py --scer R64_genomic.fna.gz --spom ASM294v3_genomic.fna.gz \
        --out sim --depth Scer=75 --depth Spom=75 --hic-pairs 4000000
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import math
import random
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
#: The sequences kept, renamed: R64's 16 chromosomes and mitochondrion, ASM294v3's 3 and its.
ROMAN = [
    "I",
    "II",
    "III",
    "IV",
    "V",
    "VI",
    "VII",
    "VIII",
    "IX",
    "X",
    "XI",
    "XII",
    "XIII",
    "XIV",
    "XV",
    "XVI",
]
SCER_NAMES = {
    **{acc: f"Scer_chr{ROMAN[i]}" for i, acc in enumerate(
        ["NC_001133.9", "NC_001134.8", "NC_001135.5", "NC_001136.10", "NC_001137.3", "NC_001138.5",
         "NC_001139.9", "NC_001140.6", "NC_001141.2", "NC_001142.9", "NC_001143.9", "NC_001144.5",
         "NC_001145.3", "NC_001146.8", "NC_001147.6", "NC_001148.4"])},
    "NC_001224.1": "Scer_chrM",
}  # fmt: skip
SPOM_NAMES = {"NC_003424.3": "Spom_chrI", "NC_003423.3": "Spom_chrII", "NC_003421.2": "Spom_chrIII",
              "NC_088682.1": "Spom_chrM"}  # fmt: skip
#: Centromeres (1-based, a point inside each): R64's annotation; S. pombe's central
#: cores, PomBase's (cnt1, cnt2, cnt3), their middles.
CENTROMERES = {
    "Scer_chrI": 151_523, "Scer_chrII": 238_265, "Scer_chrIII": 114_443, "Scer_chrIV": 449_766,
    "Scer_chrV": 152_045, "Scer_chrVI": 148_568, "Scer_chrVII": 496_979, "Scer_chrVIII": 105_644,
    "Scer_chrIX": 355_687, "Scer_chrX": 436_366, "Scer_chrXI": 440_187, "Scer_chrXII": 150_887,
    "Scer_chrXIII": 268_090, "Scer_chrXIV": 628_816, "Scer_chrXV": 326_643, "Scer_chrXVI": 556_015,
    "Spom_chrI": 3_771_000, "Spom_chrII": 1_623_500, "Spom_chrIII": 1_104_000,
}  # fmt: skip
CENTROMERE_SPREAD = 15_000
#: The mitochondrion's copies per nuclear genome (the benchmark's MITO_COPIES).
MITO_COPIES = 5
#: Nanopore reads: R10.4.1's models, of a sup basecall (identity mean, max, sd;
#: length mean, sd), and Badread's artifacts at half its defaults.
ONT_IDENTITY = (99.0, 99.8, 0.5)
ONT_LENGTH = (15_000, 12_000)
ONT_JUNK, ONT_RANDOM, ONT_CHIMERAS = 0.5, 0.5, 0.5
ONT_GLITCHES = (10_000, 25, 25)
#: Hi-C: the medium set's rates; DpnII alone, as the real pool's libraries.
HIC_TRANS = 0.12
HIC_RANDOM_LIGATION = 0.03
HIC_UNLIGATED = 0.05
HIC_DUPLICATES = 0.05
HIC_RABL = 0.15
READ_LENGTH = 150
SHORT_READ_ERRORS = 0.002


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line.strip().upper())
    return {n: "".join(s) for n, s in records.items()}


def write_fasta(records: dict[str, str], path: Path, depth: bool = False) -> None:
    with path.open("w") as handle:
        for name, sequence in records.items():
            header = name + (
                f" depth={MITO_COPIES} circular=true"
                if depth and name.endswith("_chrM")
                else ""
            )
            handle.write(f">{header}\n")
            for i in range(0, len(sequence), 80):
                handle.write(sequence[i : i + 80] + "\n")


class Gz:
    """A gzipped file written through pigz."""

    def __init__(self, path: Path):
        self.raw = path.open("wb")
        self.process = subprocess.Popen(
            ["pigz", "-p", "2", "-c"], stdin=subprocess.PIPE, stdout=self.raw
        )

    def write(self, text: str) -> None:
        assert self.process.stdin is not None
        self.process.stdin.write(text.encode("ascii"))

    def close(self) -> None:
        assert self.process.stdin is not None
        self.process.stdin.close()
        self.process.wait()
        self.raw.close()


def badread(reference: Path, depth: float, seed: int, out: Path) -> Path:
    with out.open("w") as sink:
        subprocess.run(
            [
                "badread", "simulate", "--reference", str(reference), "--quantity", f"{depth:g}x",
                "--error_model", "nanopore2023", "--qscore_model", "nanopore2023",
                "--identity", ",".join(f"{x:g}" for x in ONT_IDENTITY),
                "--length", ",".join(str(x) for x in ONT_LENGTH),
                "--junk_reads", f"{ONT_JUNK:g}", "--random_reads", f"{ONT_RANDOM:g}",
                "--chimeras", f"{ONT_CHIMERAS:g}", "--glitches", ",".join(str(x) for x in ONT_GLITCHES),
                "--seed", str(seed),
            ],
            check=True, stdout=sink, stderr=subprocess.DEVNULL,
        )  # fmt: skip
    return out


def nanopore(
    genomes: dict[str, dict[str, str]],
    depth: dict[str, float],
    chunks: int,
    out: Path,
    seed: int,
) -> None:
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    jobs = []
    for species, genome in genomes.items():
        reference = work / f"{species}.badread.fa"
        write_fasta(genome, reference, depth=True)
        for chunk in range(chunks):
            jobs.append((species, reference, depth[species] / chunks, seed + 100 * len(jobs),
                         work / f"{species}.{chunk}.fastq"))  # fmt: skip
    with ThreadPoolExecutor(max_workers=len(jobs)) as pool:
        list(pool.map(lambda job: badread(*job[1:]), jobs))
    (out / "ont").mkdir(exist_ok=True)
    for species in genomes:
        sink = Gz(out / "ont" / f"{species}.fastq.gz")
        for _, _, _, _, path in (job for job in jobs if job[0] == species):
            with path.open() as handle:
                for line in handle:
                    sink.write(line)
            path.unlink()
        sink.close()


def hic(genomes: dict[str, dict[str, str]], pairs: int, out: Path, seed: int) -> None:
    """The pool's Hi-C pairs: make_benchmark_data.hic_pairs, DpnII alone, the
    mitochondria in (by their copies), whose contacts are within themselves or a
    random ligation's."""
    rng = random.Random(seed)
    sequences = {n: s for g in genomes.values() for n, s in g.items()}
    sites = {
        n: [m.start() for m in re.finditer("GATC", s)] for n, s in sequences.items()
    }
    species_names = list(genomes)
    # Each sequence's weight in the pool's DNA: its length, its copies.
    weight = {
        n: len(s) * (MITO_COPIES if n.endswith("_chrM") else 1)
        for n, s in sequences.items()
    }
    per_species = {sp: [n for n in genomes[sp]] for sp in species_names}
    nuclear = {
        sp: [n for n in genomes[sp] if not n.endswith("_chrM")] for sp in species_names
    }
    # Each species' share of the library: its DNA's (equal cells of each).
    share = [sum(weight[n] for n in per_species[sp]) for sp in species_names]
    quality = "I" * READ_LENGTH

    def site_in(names: list[str]) -> tuple[str, int]:
        name = rng.choices(names, weights=[weight[n] for n in names])[0]
        return name, rng.randrange(len(sites[name]))

    def centromere_site(name: str) -> int:
        target = int(rng.gauss(CENTROMERES[name] - 1, CENTROMERE_SPREAD))
        target = min(len(sequences[name]) - 1, max(0, target))
        return min(bisect.bisect_left(sites[name], target), len(sites[name]) - 1)

    def nearby_site(name: str, index: int) -> int:
        here, length = sites[name][index], len(sequences[name])
        while True:
            distance = math.exp(rng.uniform(math.log(1_000), math.log(length)))
            target = here + rng.choice((-1, 1)) * distance
            if 0 <= target < length:
                break
        return min(bisect.bisect_left(sites[name], target), len(sites[name]) - 1)

    def mutate(read: str) -> str:
        n_errors = rng.binomialvariate(len(read), SHORT_READ_ERRORS)
        if not n_errors:
            return read
        chars = list(read)
        for position in rng.sample(range(len(read)), n_errors):
            chars[position] = rng.choice("ACGT".replace(chars[position], "") or "A")
        return "".join(chars)

    (out / "pool").mkdir(parents=True, exist_ok=True)
    sink_1, sink_2 = (
        Gz(out / "pool" / "hic_R1.fastq.gz"),
        Gz(out / "pool" / "hic_R2.fastq.gz"),
    )
    batch_1: list[str] = []
    batch_2: list[str] = []
    made, last = 0, None
    while made < pairs:
        if last is not None and rng.random() < HIC_DUPLICATES:
            read_1, read_2, label = last
        else:
            species = rng.choices(species_names, weights=share)[0]
            name_a, index_a = site_in(per_species[species])
            insert = max(READ_LENGTH + 20, int(rng.gauss(350, 80)))
            roll = rng.random()
            if roll < HIC_UNLIGATED:
                start = sites[name_a][index_a]
                molecule = sequences[name_a][
                    max(0, start - insert // 2) : start + insert // 2
                ]
                label = f"{name_a}:{start}:unligated"
            else:
                if roll < HIC_UNLIGATED + HIC_RANDOM_LIGATION:
                    other = rng.choices(species_names, weights=share)[0]
                    name_b, index_b = site_in(per_species[other])
                elif (
                    roll < HIC_UNLIGATED + HIC_RANDOM_LIGATION + HIC_TRANS
                    and not name_a.endswith("_chrM")
                    and len(nuclear[species]) > 1
                ):
                    other_name = rng.choice(
                        [n for n in nuclear[species] if n != name_a]
                    )
                    if rng.random() < HIC_RABL:
                        index_a = centromere_site(name_a)
                        name_b, index_b = other_name, centromere_site(other_name)
                    else:
                        name_b, index_b = site_in([other_name])
                else:
                    name_b, index_b = name_a, nearby_site(name_a, index_a)
                split = rng.randint(30, insert - 30)
                site_a, site_b = sites[name_a][index_a], sites[name_b][index_b]
                seq_a, seq_b = sequences[name_a], sequences[name_b]
                part_a = seq_a[max(0, site_a + 4 - split) : site_a + 4]
                if rng.random() < 0.5:
                    part_b = seq_b[site_b : site_b + insert - split]
                else:
                    part_b = revcomp(
                        seq_b[max(0, site_b + 4 - (insert - split)) : site_b + 4]
                    )
                molecule = part_a + part_b
                label = f"{name_a}:{site_a}:DpnII {name_b}:{site_b}:DpnII"
            if rng.random() < 0.5:
                molecule = revcomp(molecule)
            if len(molecule) < READ_LENGTH:
                continue
            read_1 = mutate(molecule[:READ_LENGTH])
            read_2 = mutate(revcomp(molecule)[:READ_LENGTH])
        last = (read_1, read_2, label)
        batch_1.append(
            f"@hic_{made:08d} {label}\n{read_1}\n+\n{quality[: len(read_1)]}\n"
        )
        batch_2.append(
            f"@hic_{made:08d} {label}\n{read_2}\n+\n{quality[: len(read_2)]}\n"
        )
        made += 1
        if len(batch_1) == 50_000 or made == pairs:
            sink_1.write("".join(batch_1))
            sink_2.write("".join(batch_2))
            batch_1.clear()
            batch_2.clear()
    sink_1.close()
    sink_2.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--scer", type=Path, required=True, help="R64's genomic FASTA (gzipped)"
    )
    parser.add_argument(
        "--spom", type=Path, required=True, help="ASM294v3's genomic FASTA (gzipped)"
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--depth", action="append", default=["Scer=75", "Spom=75"], metavar="SPECIES=X"
    )
    parser.add_argument(
        "--chunks", type=int, default=2, help="Badread's processes a species"
    )
    parser.add_argument("--hic-pairs", type=int, default=4_000_000)
    parser.add_argument("--seed", type=int, default=20261205)
    parser.add_argument("--skip-ont", action="store_true")
    parser.add_argument("--skip-hic", action="store_true")
    args = parser.parse_args()
    depth = {k: float(v) for k, _, v in (d.partition("=") for d in args.depth)}

    genomes = {
        "Scer": {
            SCER_NAMES[n]: s
            for n, s in read_fasta(args.scer).items()
            if n in SCER_NAMES
        },
        "Spom": {
            SPOM_NAMES[n]: s
            for n, s in read_fasta(args.spom).items()
            if n in SPOM_NAMES
        },
    }
    (args.out / "references").mkdir(parents=True, exist_ok=True)
    for species, genome in genomes.items():
        write_fasta(genome, args.out / "references" / f"{species}.fa")
    if not args.skip_hic:
        hic(genomes, args.hic_pairs, args.out, args.seed)
    if not args.skip_ont:
        nanopore(genomes, depth, args.chunks, args.out, args.seed)


if __name__ == "__main__":
    main()
