"""The real pool, from download.sh's prefixes in ./raw: whole records only, to depth.

Each species' nanopore reads apart; the Hi-C, WGS and RNA-seq pairs of the two
species pooled, a library each, as one pool's libraries would hold them; the
samplesheets; and provenance.tsv, what was taken from where. The downloads are
prefixes of ENA's gzipped FASTQ files, cut mid-record: the partial last record
is left out. The depths are those the run of 28 Nov 2026 ended with
(docs/real-runs.md), cut while it ran to fit its disk: each library takes the
first pairs of each run, as the run did.

    python3 -I prepare.py <folder of ./raw>
"""

import csv
import gzip
import sys
import zlib
from pathlib import Path

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
RAW, OUT, POOL = ROOT / "raw", ROOT / "pool", "yeasts"
#: A species' nanopore bases, all of a prefix (about 115x); the pipeline keeps
#: --ont_max_depth of them (Filtlong).
ONT_BASES = 1_500_000_000
#: A species' Hi-C pairs.
HIC_PAIRS = 2_000_000
#: A species' WGS pairs: 40x of 12.6 and 12.1 Mb in 2x151 bp pairs.
WGS_PAIRS = {"Spom": 1_670_000, "Scer": 1_600_000}
#: A species' pairs in each RNA-seq library.
RNA_PAIRS = 2_000_000


def records(path: Path):
    """The whole FASTQ records of a gzipped file, which may end mid-record."""
    decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
    pending, tail = [], b""
    with path.open("rb") as handle:
        while chunk := handle.read(1 << 22):
            data = decompressor.decompress(chunk)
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


def take_reads(source: Path, sink: Path, most_bases: int) -> tuple[int, int]:
    reads = bases = 0
    with gzip.open(sink, "wb", compresslevel=1) as out:
        for record in records(source):
            out.write(b"\n".join(record) + b"\n")
            reads, bases = reads + 1, bases + len(record[1])
            if bases >= most_bases:
                break
    return reads, bases


def take_pairs(one: Path, two: Path, most: int, out1, out2) -> tuple[int, int]:
    pairs = bases = 0
    # Not strict: the two mates' prefixes are cut at different bytes, so they
    # hold different numbers of records.
    for first, second in zip(records(one), records(two), strict=False):
        if first[0].split()[0] != second[0].split()[0]:
            raise ValueError(f"{one}, {two}: pair {pairs + 1} is not one pair")
        out1.write(b"\n".join(first) + b"\n")
        out2.write(b"\n".join(second) + b"\n")
        pairs, bases = pairs + 1, bases + len(first[1]) + len(second[1])
        if pairs >= most:
            break
    if pairs < most:
        raise ValueError(f"{one}: {pairs:,} pairs, not {most:,}")
    return pairs, bases


#: Each pooled library: its file's name, and each species' run and prefixes.
LIBRARIES = [
    ("hic", [
        ("Spom", "SRR12692583", "Spom_hic_1.part.gz", "Spom_hic_2.part.gz", HIC_PAIRS),
        ("Scer", "SRR5077811", "Scer_hic_1.part.gz", "Scer_hic_2.part.gz", HIC_PAIRS),
    ]),
    ("wgs", [
        ("Spom", "SRR13602373", "Spom_wgs_1.part.gz", "Spom_wgs_2.part.gz", WGS_PAIRS["Spom"]),
        ("Scer", "SRR37344480", "SRR37344480_1.fastq.gz", "SRR37344480_2.fastq.gz", WGS_PAIRS["Scer"]),
    ]),
    ("rna_wt_1", [
        ("Spom", "SRR35259339", "SRR35259339_1.part.gz", "SRR35259339_2.part.gz", RNA_PAIRS),
        ("Scer", "SRR20139750", "SRR20139750_1.part.gz", "SRR20139750_2.part.gz", RNA_PAIRS),
    ]),
    ("rna_wt_2", [
        ("Spom", "SRR35259338", "SRR35259338_1.part.gz", "SRR35259338_2.part.gz", RNA_PAIRS),
        ("Scer", "SRR20139749", "SRR20139749_1.part.gz", "SRR20139749_2.part.gz", RNA_PAIRS),
    ]),
]  # fmt: skip


def main() -> None:
    (OUT / "ont").mkdir(parents=True, exist_ok=True)
    taken = []
    for species, run in [("Spom", "SRR37366436"), ("Scer", "SRR37344447")]:
        reads, bases = take_reads(
            RAW / f"{species}_ont.part.gz",
            OUT / "ont" / f"{species}.fastq.gz",
            ONT_BASES,
        )
        taken.append([species, "ont", run, reads, bases])
        print(f"{species} ont {run}: {reads:,} reads, {bases:,} bases", flush=True)
    for library, runs in LIBRARIES:
        with (
            gzip.open(OUT / f"{library}_R1.fastq.gz", "wb", compresslevel=1) as out1,
            gzip.open(OUT / f"{library}_R2.fastq.gz", "wb", compresslevel=1) as out2,
        ):
            for species, run, one, two, most in runs:
                pairs, bases = take_pairs(RAW / one, RAW / two, most, out1, out2)
                taken.append([species, library, run, pairs, bases])
                print(
                    f"{species} {library} {run}: {pairs:,} pairs, {bases:,} bases",
                    flush=True,
                )
    with (OUT / "species.csv").open("w", newline="") as handle:
        rows = csv.writer(handle)
        rows.writerow(["species", "pool", "ont", "chemistry", "genome_size", "ploidy", "n_chromosomes", "busco_lineage", "genetic_code", "telomere_repeat"])  # fmt: skip
        rows.writerow(["Spom", POOL, "ont/Spom.fastq.gz", "r9", "12.6m", 1, 3, "ascomycota_odb12", 1, "NA"])  # fmt: skip
        rows.writerow(["Scer", POOL, "ont/Scer.fastq.gz", "r10", "12.1m", 1, 16, "saccharomycetes_odb12", 1, "NA"])  # fmt: skip
    with (OUT / "libraries.csv").open("w", newline="") as handle:
        rows = csv.writer(handle)
        rows.writerow(["library", "pool", "type", "fastq_1", "fastq_2", "condition", "replicate", "enzymes"])  # fmt: skip
        rows.writerow(["hic", POOL, "hic", "hic_R1.fastq.gz", "hic_R2.fastq.gz", "", "", "DpnII"])  # fmt: skip
        rows.writerow(["wgs", POOL, "wgs", "wgs_R1.fastq.gz", "wgs_R2.fastq.gz", "", "", ""])  # fmt: skip
        rows.writerow(["rna-wt-1", POOL, "rnaseq", "rna_wt_1_R1.fastq.gz", "rna_wt_1_R2.fastq.gz", "WT", 1, ""])  # fmt: skip
        rows.writerow(["rna-wt-2", POOL, "rnaseq", "rna_wt_2_R1.fastq.gz", "rna_wt_2_R2.fastq.gz", "WT", 2, ""])  # fmt: skip
    with (OUT / "provenance.tsv").open("w", newline="") as handle:
        rows = csv.writer(handle, delimiter="\t")
        rows.writerow(["species", "library", "run", "reads_or_pairs", "bases"])
        rows.writerows(taken)


if __name__ == "__main__":
    main()
