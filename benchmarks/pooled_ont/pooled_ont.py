"""Pooled nanopore reads, assembled together and binned with Hi-C: how close do
they come to each species' own reads, assembled apart?

Five commands, on one mix (``mix_reads.py``'s folder) and one meta-assembly:

``assign``
    Maps the pooled reads to the meta-assembly (minimap2) and keeps each read's
    primary alignment: ``reads.tsv.gz`` (read, contig, mapping quality, bases
    aligned).
``evaluate``
    With the reads' origins (``origin.tsv.gz``), the bins (metaTOR's
    ``binning.txt``) and the references: each contig's species (the origin of
    the reads aligned to it), each bin's species and purity, each species'
    completeness in its bins (every bin whose bases are most its: metaTOR's
    recursive step can cut a genome into several), the reads' split by bin
    against their origin, and QUAST on each species' bins and on its own
    assembly (``--baseline``).
    Writes ``contigs.tsv``, ``bins.tsv``, ``species.tsv``, ``split.tsv``,
    ``quast.tsv`` and ``summary.json`` to ``--out``.
``split``
    Writes each bin's reads, the bin named after the reference its contigs
    align to most (minimap2), as plexembler's ``--input`` takes a species'
    reads: ``<out>/<species>.fastq.gz``, and ``bins.tsv``, each bin's name.
``contacts``
    Gives each contig metaTOR left unbinned to the species whose bins its Hi-C
    pairs touch most, for their size, when they touch one species' far more
    than the others': ``contacts.tsv``, and ``binning.txt``, for ``evaluate``
    and ``split``.
``scaffold``
    Scaffolds each bin, or each species' own contigs, with YaHS and the Hi-C
    pairs of its contigs, and compares the scaffolds with the references.

Every tool runs from PATH: minimap2, and for ``scaffold`` samtools and YaHS;
QUAST as ``--quast`` says.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import json
import re
import subprocess
from pathlib import Path

#: QUAST's options, as benchmarks/evaluate.py runs it: misassemblies between
#: pieces of over 10 kb, alignments of 90 % identity.
QUAST_OPTIONS = ["--extensive-mis-size", "10000", "--min-identity", "90", "--fast"]
MISASSEMBLY_SIZE = 10_000
#: The mapping quality a read's primary alignment needs to be given its
#: contig's bin, for the strict split.
STRICT_MAPQ = 20
UNBINNED = "unbinned"
UNMAPPED = "unmapped"
#: The organelles of the references, by their names' ends: the simulations' and
#: the benchmark's <species>_chrM, R64's and ASM294v3's mitochondria.
ORGANELLES = ("_chrM", "NC_001224.1", "NC_088682.1")


def read_fasta_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    name = None
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line.strip())
    return {n: "".join(s) for n, s in records.items()}


def write_fasta(records: dict[str, str], path: Path) -> None:
    with path.open("w") as handle:
        for name, sequence in records.items():
            handle.write(f">{name}\n")
            for i in range(0, len(sequence), 80):
                handle.write(sequence[i : i + 80] + "\n")


def pairs(values: list[str] | None) -> dict[str, str]:
    out = {}
    for value in values or []:
        name, _, rest = value.partition("=")
        out[name] = rest
    return out


def read_binning(path: Path) -> dict[str, str]:
    """Each binned contig's bin: metaTOR's binning.txt (contig, bin), or a
    contig_data_final.txt (its Name and Final_cluster columns; ND is none)."""
    out: dict[str, str] = {}
    with path.open() as handle:
        first = handle.readline()
        handle.seek(0)
        if "Final_cluster" in first:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["Final_cluster"] not in ("ND", "", "-"):
                    out[row["Name"]] = row["Final_cluster"]
        else:
            for line in handle:
                fields = line.split()
                if len(fields) >= 2:
                    out[fields[0]] = fields[1]
    return out


def read_origin(path: Path) -> dict[str, str]:
    with gzip.open(path, "rt") as handle:
        return dict(line.rstrip("\n").split("\t") for line in handle)


def read_assignments(path: Path) -> dict[str, tuple[str, int, int]]:
    out = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            read, contig, mapq, aligned = line.rstrip("\n").split("\t")
            out[read] = (contig, int(mapq), int(aligned))
    return out


# --- assign -----------------------------------------------------------------


def assign(args: argparse.Namespace) -> None:
    """Each read's primary alignment on the assembly: the one minimap2 calls
    primary (tp:A:P) with the most bases aligned."""
    command = [
        "minimap2", "-x", args.preset, "-t", str(args.threads), "--secondary=no", "-c" if args.cigar else "",
        str(args.assembly), str(args.reads),
    ]  # fmt: skip
    command = [c for c in command if c]
    best: dict[str, tuple[str, int, int]] = {}
    with subprocess.Popen(
        command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True
    ) as process:
        assert process.stdout is not None
        for line in process.stdout:
            fields = line.split("\t")
            if "tp:A:P" not in fields[12:]:
                continue
            read, contig, aligned, mapq = (
                fields[0],
                fields[5],
                int(fields[10]),
                int(fields[11]),
            )
            if read not in best or aligned > best[read][2]:
                best[read] = (contig, mapq, aligned)
    if process.returncode:
        raise SystemExit(f"minimap2 failed: {process.returncode}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.out, "wt") as handle:
        for read, (contig, mapq, aligned) in best.items():
            handle.write(f"{read}\t{contig}\t{mapq}\t{aligned}\n")


# --- evaluate ---------------------------------------------------------------


def quast_report(
    quast: list[str],
    assembly: Path,
    reference: Path,
    out: Path,
    threads: int,
    min_alignment: int | None = None,
) -> dict[str, str]:
    command = [
        *quast,
        str(assembly),
        "-r",
        str(reference),
        "-o",
        str(out),
        "-t",
        str(threads),
        *QUAST_OPTIONS,
    ]
    if min_alignment is not None:
        command += ["--min-alignment", str(min_alignment)]
    subprocess.run(
        command, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
    )
    with (out / "report.tsv").open(newline="") as handle:
        return {
            row[0]: row[1] for row in csv.reader(handle, delimiter="\t") if len(row) > 1
        }


def is_organelle(name: str) -> bool:
    return name.endswith(ORGANELLES)


def organelle_cover(report: Path) -> str:
    """The share of the reference's organelles that the assembly's alignments
    cover, in a QUAST report's folder (genome_info.txt, its maximal covered
    length); NA without organelles."""
    path = report / "genome_stats" / "genome_info.txt"
    total = covered = 0
    if path.exists():
        for line in path.read_text().splitlines():
            match = re.match(
                r"\s+(\S+) \(total length: (\d+) bp.*maximal covered length: (\d+) bp\)",
                line,
            )
            if match and is_organelle(match.group(1)):
                total += int(match.group(2))
                covered += int(match.group(3))
    return f"{100 * covered / total:.1f}" if total else "NA"


def quast_row(
    quast: list[str], assembly: Path, reference: Path, out: Path, threads: int
) -> dict[str, str]:
    """An assembly against its reference: its sequences and length, the genome
    fraction, NGA50, its errors per 100 kb, and its misassemblies between
    pieces of over 10 kb (a second run, of alignments that long); then the same
    against the nuclear genome alone (a third run, without the organelles,
    whose contigs then align nowhere), and the share of the organelles that
    the assembly covers: a mitochondrion's errors, or its absence, apart."""
    report = quast_report(quast, assembly, reference, out / "all", threads)
    long = quast_report(
        quast, assembly, reference, out / "long", threads, MISASSEMBLY_SIZE
    )
    mismatches = float(report.get("# mismatches per 100 kbp", "0"))
    indels = float(report.get("# indels per 100 kbp", "0"))
    nuclear_fasta = out / "nuclear_reference.fa"
    write_fasta(
        {n: s for n, s in read_fasta(reference).items() if not is_organelle(n)},
        nuclear_fasta,
    )
    nuclear = quast_report(quast, assembly, nuclear_fasta, out / "nuclear", threads)
    nuclear_fasta.unlink()
    nuclear_errors = float(nuclear.get("# mismatches per 100 kbp", "0")) + float(
        nuclear.get("# indels per 100 kbp", "0")
    )
    return {
        "sequences": report.get("# contigs (>= 0 bp)", report.get("# contigs", "NA")),
        "length": report.get(
            "Total length (>= 0 bp)", report.get("Total length", "NA")
        ),
        "genome_fraction": report.get("Genome fraction (%)", "NA"),
        "nga50": report.get("NGA50", "NA"),
        "largest_alignment": report.get("Largest alignment", "NA"),
        "misassemblies_10kb": long.get("# misassemblies", "0"),
        "errors_per_100kb": f"{mismatches + indels:.2f}",
        "mismatches_per_100kb": f"{mismatches:.2f}",
        "indels_per_100kb": f"{indels:.2f}",
        "nuclear_genome_fraction": nuclear.get("Genome fraction (%)", "NA"),
        "nuclear_errors_per_100kb": f"{nuclear_errors:.2f}",
        "organelles_covered": organelle_cover(out / "all"),
    }


def joined_references(references: dict[str, Path], workdir: Path) -> Path:
    """The species' references in one FASTA, each sequence named
    ``<species>|<name>``."""
    workdir.mkdir(parents=True, exist_ok=True)
    joined = workdir / "references.fa"
    with joined.open("w") as handle:
        for species, path in references.items():
            for name, sequence in read_fasta(path).items():
                handle.write(f">{species}|{name}\n{sequence}\n")
    return joined


def reference_hits(
    assembly: Path, references: dict[str, Path], threads: int, workdir: Path
):
    """Each contig's bases aligned to each species' reference: minimap2's
    primary alignments (asm20), each stretch of a contig given to the species
    it matches best. A stretch of another species than the contig's, such as a
    subtelomeric repeat of a sister species joined to a chromosome's end,
    counts as foreign."""
    result = subprocess.run(
        ["minimap2", "-x", "asm20", "-t", str(threads), "--secondary=no",
         str(joined_references(references, workdir)), str(assembly)],
        check=True, capture_output=True, text=True,
    )  # fmt: skip
    hits: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if "tp:A:P" in fields[12:]:
            hits[fields[0]][fields[5].split("|", 1)[0]] += int(fields[3]) - int(
                fields[2]
            )
    return hits


def evaluate(args: argparse.Namespace) -> None:
    out: Path = args.out
    out.mkdir(parents=True, exist_ok=True)
    lengths = read_fasta_lengths(args.assembly)
    origin = read_origin(args.origin)
    reads = read_assignments(args.reads)
    binning = read_binning(args.binning) if args.binning else {}
    references = {name: Path(p) for name, p in pairs(args.reference).items()}
    baselines = {name: Path(p) for name, p in pairs(args.baseline).items()}
    species_names = sorted(set(origin.values()))

    # Each contig's species: the origin of the bases aligned to it.
    by_contig: dict[str, collections.Counter] = collections.defaultdict(
        collections.Counter
    )
    for read, (contig, _mapq, aligned) in reads.items():
        if read in origin:
            by_contig[contig][origin[read]] += aligned
    # Each contig's bases aligned to each species' reference, with references.
    hits = (
        reference_hits(args.assembly, references, args.threads, out / "references")
        if references
        else {}
    )
    contig_species: dict[str, str] = {}
    contig_rows = []
    for contig, length in sorted(lengths.items(), key=lambda item: -item[1]):
        counts = by_contig.get(contig, collections.Counter())
        total = sum(counts.values())
        species, top = counts.most_common(1)[0] if counts else ("none", 0)
        if not counts and hits.get(contig):
            # No read on it (a contig of a few hundred bases): the reference it aligns to.
            species = max(hits[contig].items(), key=lambda item: item[1])[0]
        contig_species[contig] = species
        contig_rows.append(
            {
                "contig": contig,
                "length": length,
                "depth": f"{total / length:.1f}" if length else "0",
                "species": species,
                "purity": f"{100 * top / total:.2f}" if total else "NA",
                "bin": binning.get(contig, UNBINNED),
                "aligned_bp": ";".join(
                    f"{s}:{bp}" for s, bp in hits.get(contig, {}).items()
                ),
                "foreign_bp": sum(
                    bp for s, bp in hits.get(contig, {}).items() if s != species
                ),
            }
        )

    # Each bin's species and purity, in bases of its contigs.
    bins: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    for contig, bin_name in binning.items():
        bins[bin_name][contig_species.get(contig, "none")] += lengths.get(contig, 0)
    bin_species = {name: counts.most_common(1)[0][0] for name, counts in bins.items()}
    species_bp = collections.Counter()
    for contig, length in lengths.items():
        species_bp[contig_species[contig]] += length
    bin_rows = []
    for name, counts in sorted(bins.items(), key=lambda item: -sum(item[1].values())):
        size = sum(counts.values())
        top_species, top = counts.most_common(1)[0]
        bin_rows.append(
            {
                "bin": name,
                "contigs": sum(1 for c, b in binning.items() if b == name),
                "length": size,
                "species": top_species,
                "purity": f"{100 * top / size:.3f}",
                "share_of_species": f"{100 * top / species_bp[top_species]:.2f}"
                if species_bp[top_species]
                else "NA",
                "others": ";".join(
                    f"{s}:{bp}" for s, bp in counts.items() if s != top_species
                ),
                # Its contigs' bases aligned to another species' reference than the bin's.
                "foreign_bp": sum(
                    bp
                    for c, b in binning.items()
                    if b == name
                    for s, bp in hits.get(c, {}).items()
                    if s != top_species
                ),
            }
        )

    # Each species: its contigs, how many in its bins (every bin whose bases are
    # most its, as bins named after the same closest genome would be merged), how
    # many unbinned or in another species' bin.
    species_rows = []
    for species in species_names:
        contigs = [c for c in lengths if contig_species[c] == species]
        own_bins = sorted(
            (b for b in bins if bin_species[b] == species),
            key=lambda b: -bins[b][species],
        )
        in_bins = sum(lengths[c] for c in contigs if binning.get(c) in own_bins)
        unbinned = [c for c in contigs if c not in binning]
        elsewhere = [c for c in contigs if c in binning and binning[c] not in own_bins]
        total = sum(lengths[c] for c in contigs)
        bins_size = sum(sum(bins[b].values()) for b in own_bins)
        bins_own = sum(bins[b][species] for b in own_bins)
        species_rows.append(
            {
                "species": species,
                "contigs": len(contigs),
                "bp": total,
                "bins": len(own_bins),
                "its_bins": ";".join(own_bins) or "none",
                "in_its_bins_bp": in_bins,
                "completeness": f"{100 * in_bins / total:.2f}" if total else "NA",
                "contamination": f"{100 * (bins_size - bins_own) / bins_size:.3f}"
                if bins_size
                else "NA",
                "unbinned": ";".join(
                    f"{c}:{lengths[c]}"
                    for c in sorted(unbinned, key=lambda c: -lengths[c])
                ),
                "unbinned_bp": sum(lengths[c] for c in unbinned),
                "in_other_bins": ";".join(
                    f"{c}:{lengths[c]}:{binning[c]}" for c in elsewhere
                ),
            }
        )

    # The reads, split by their contig's bin, against their origin.
    split = {s: collections.Counter() for s in species_names}
    for read, truth in origin.items():
        hit = reads.get(read)
        if hit is None:
            split[truth]["unmapped"] += 1
            continue
        contig, mapq, _aligned = hit
        bin_name = binning.get(contig)
        if bin_name is None:
            split[truth]["unbinned_contig"] += 1
            continue
        given = bin_species[bin_name]
        split[truth]["right" if given == truth else "wrong"] += 1
        if mapq >= STRICT_MAPQ:
            split[truth]["right_strict" if given == truth else "wrong_strict"] += 1
        else:
            split[truth]["low_mapq"] += 1
    received = collections.Counter()
    received_wrong = collections.Counter()
    for read, truth in origin.items():
        hit = reads.get(read)
        if hit and hit[0] in binning:
            given = bin_species[binning[hit[0]]]
            received[given] += 1
            if given != truth:
                received_wrong[given] += 1
    split_rows = []
    for species in species_names:
        counts = split[species]
        total = sum(
            counts[k] for k in ("unmapped", "unbinned_contig", "right", "wrong")
        )
        split_rows.append(
            {
                "species": species,
                "reads": total,
                "given_its_species": f"{100 * counts['right'] / total:.3f}",
                "given_another": f"{100 * counts['wrong'] / total:.4f}",
                "on_unbinned_contigs": f"{100 * counts['unbinned_contig'] / total:.3f}",
                "unmapped": f"{100 * counts['unmapped'] / total:.3f}",
                "precision": f"{100 * (received[species] - received_wrong[species]) / received[species]:.4f}"
                if received[species]
                else "NA",
                "given_its_species_mapq20": f"{100 * counts['right_strict'] / total:.3f}",
                "given_another_mapq20": f"{100 * counts['wrong_strict'] / total:.4f}",
            }
        )

    # QUAST: each species' bin, and its own assembly.
    quast_rows = []
    if args.quast and references:
        records = read_fasta(args.assembly)
        workdir = out / "quast"
        workdir.mkdir(exist_ok=True)
        for row in species_rows:
            species = row["species"]
            if species not in references:
                continue
            own_bins = set(row["its_bins"].split(";")) - {"none"}
            if own_bins:
                fasta = workdir / f"{species}.bin.fa"
                write_fasta(
                    {c: records[c] for c in records if binning.get(c) in own_bins},
                    fasta,
                )
                quast_rows.append(
                    {"species": species, "assembly": "pooled: its bin", **quast_row(
                        args.quast.split(), fasta, references[species], workdir / f"{species}_bin", args.threads)}
                )  # fmt: skip
            # The species' contigs, binned or not: what the meta-assembly made of it.
            fasta = workdir / f"{species}.all.fa"
            write_fasta(
                {c: records[c] for c in records if contig_species[c] == species}, fasta
            )
            quast_rows.append(
                {"species": species, "assembly": "pooled: all its contigs", **quast_row(
                    args.quast.split(), fasta, references[species], workdir / f"{species}_all", args.threads)}
            )  # fmt: skip
            if species in baselines:
                # The same for every meta-assembly of the mix: once, beside their evaluations.
                cache = out.parent / "own_quast" / species / "row.json"
                row = json.loads(cache.read_text()) if cache.exists() else {}
                if "nuclear_errors_per_100kb" not in row:
                    cache.parent.mkdir(parents=True, exist_ok=True)
                    row = quast_row(
                        args.quast.split(),
                        baselines[species],
                        references[species],
                        cache.parent,
                        args.threads,
                    )
                    cache.write_text(json.dumps(row))
                quast_rows.append(
                    {"species": species, "assembly": "its own reads", **row}
                )

    def write(name: str, rows: list[dict]) -> None:
        if not rows:
            return
        with (out / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    write("contigs.tsv", contig_rows)
    write("bins.tsv", bin_rows)
    write("species.tsv", species_rows)
    write("split.tsv", split_rows)
    write("quast.tsv", quast_rows)
    summary = {
        "assembly": str(args.assembly),
        "contigs": len(lengths),
        "bases": sum(lengths.values()),
        "bins": len(bins),
        "binned_contigs": sum(1 for c in lengths if c in binning),
        "chimeric_contigs": [
            r["contig"]
            for r in contig_rows
            if r["purity"] != "NA" and float(r["purity"]) < 95
        ],
        "species": species_rows,
        "split": split_rows,
        "quast": quast_rows,
        "bins_detail": bin_rows,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    for name in ("bins.tsv", "species.tsv", "split.tsv", "quast.tsv"):
        path = out / name
        if path.exists():
            print(f"== {name}")
            print(path.read_text(), end="")


# --- split ------------------------------------------------------------------


def name_bins(
    assembly: Path,
    binning: dict[str, str],
    references: dict[str, Path],
    threads: int,
    workdir: Path,
):
    """Each bin's species: the reference its contigs align to most (minimap2,
    asm20), as one would name a bin by the closest known genome."""
    joined = joined_references(references, workdir)
    aligned: dict[str, collections.Counter] = collections.defaultdict(
        collections.Counter
    )
    result = subprocess.run(
        ["minimap2", "-x", "asm20", "-t", str(threads), "--secondary=no", str(joined), str(assembly)],
        check=True, capture_output=True, text=True,
    )  # fmt: skip
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        contig, target, matches = fields[0], fields[5], int(fields[9])
        if contig in binning:
            aligned[binning[contig]][target.split("|", 1)[0]] += matches
    names = {}
    for bin_name in set(binning.values()):
        counts = aligned.get(bin_name)
        names[bin_name] = (
            counts.most_common(1)[0][0] if counts else f"unknown_{bin_name}"
        )
    return names, aligned


def split(args: argparse.Namespace) -> None:
    binning = read_binning(args.binning)
    references = {name: Path(p) for name, p in pairs(args.reference).items()}
    names, aligned = name_bins(
        args.assembly, binning, references, args.threads, args.out / "naming"
    )
    reads = read_assignments(args.reads)
    targets: dict[str, str] = {}
    for read, (contig, mapq, _aligned) in reads.items():
        if contig in binning and mapq >= args.min_mapq:
            targets[read] = names[binning[contig]]
    args.out.mkdir(parents=True, exist_ok=True)
    handles = {}
    counts = collections.Counter()
    bases = collections.Counter()
    for species in sorted(set(names.values())):
        raw = (args.out / f"{species}.fastq.gz").open("wb")
        pigz = subprocess.Popen(
            ["pigz", "-p", "4", "-c"], stdin=subprocess.PIPE, stdout=raw
        )
        handles[species] = (raw, pigz)
    with gzip.open(args.pool, "rt") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence, plus, quality = (
                handle.readline(),
                handle.readline(),
                handle.readline(),
            )
            species = targets.get(header[1:].split(maxsplit=1)[0])
            if species is None:
                counts["unassigned"] += 1
                bases["unassigned"] += len(sequence) - 1
                continue
            counts[species] += 1
            bases[species] += len(sequence) - 1
            handles[species][1].stdin.write(
                (header + sequence + plus + quality).encode()
            )
    for raw, pigz in handles.values():
        pigz.stdin.close()
        pigz.wait()
        raw.close()
    with (args.out / "bins.tsv").open("w") as handle:
        handle.write("bin\tspecies\taligned_to_each_reference\n")
        for bin_name, species in sorted(names.items()):
            detail = ";".join(f"{s}:{n}" for s, n in aligned.get(bin_name, {}).items())
            handle.write(f"{bin_name}\t{species}\t{detail}\n")
    with (args.out / "reads.tsv").open("w") as handle:
        handle.write("species\treads\tbases\n")
        for species in sorted(counts):
            handle.write(f"{species}\t{counts[species]}\t{bases[species]}\n")
    print(
        (args.out / "bins.tsv").read_text() + (args.out / "reads.tsv").read_text(),
        end="",
    )


# --- contacts ---------------------------------------------------------------


def contacts(args: argparse.Namespace) -> None:
    """Each unbinned contig's Hi-C pairs with each bin, and the contig given to
    the species whose bins it touches most for their size: metaTOR leaves out
    every bin under its size threshold (``--size``, 500 kb), and with it a
    species' mitochondrion, whose reads then go to no species. With
    ``--reference``, the bins are named as ``split`` names them, and the bins of
    one name weighed as one (metaTOR's recursive step can cut a genome into
    several); without, each bin is its own. A group's expected share of a
    contig's pairs, were they random, is its share of the pairs' ends on binned
    contigs; a contig is attached when there are two groups or more, it has
    ``--min-pairs`` pairs with bins, and its top group's enrichment (observed
    share over expected) is ``--min-ratio`` times the next one's: to the bin of
    that group it has the most pairs with. Writes ``contacts.tsv`` and
    ``binning.txt``: metaTOR's bins, the attached contigs in them."""
    binning = read_binning(args.binning)
    lengths = read_fasta_lengths(args.assembly)
    if args.reference:
        references = {name: Path(p) for name, p in pairs(args.reference).items()}
        group_of, _ = name_bins(
            args.assembly, binning, references, args.threads, args.out / "naming"
        )
    else:
        group_of = {b: b for b in set(binning.values())}
    touches: dict[str, collections.Counter] = collections.defaultdict(
        collections.Counter
    )
    within = collections.Counter()
    # Each group's ends of pairs, the weight a random partner is drawn by.
    ends = collections.Counter()
    with gzip.open(args.pairs, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 4)
            one, two = fields[1], fields[3]
            for contig in (one, two):
                if contig in binning:
                    ends[group_of[binning[contig]]] += 1
            if one == two:
                within[one] += 1
                continue
            if one not in binning:
                touches[one][binning.get(two, UNBINNED)] += 1
            if two not in binning:
                touches[two][binning.get(one, UNBINNED)] += 1
    total_ends = sum(ends.values())
    attached = dict(binning)
    rows = []
    for contig, length in sorted(lengths.items(), key=lambda item: -item[1]):
        if contig in binning:
            continue
        counts = touches.get(contig, collections.Counter())
        by_group = collections.Counter()
        for b, n in counts.items():
            if b != UNBINNED:
                by_group[group_of[b]] += n
        with_bins = sum(by_group.values())
        enrichment = {
            g: (by_group[g] / with_bins) / (ends[g] / total_ends)
            for g in ends
            if with_bins and ends[g]
        }
        ranked = sorted(enrichment.items(), key=lambda item: -item[1])
        top, top_ratio = ranked[0] if ranked else ("none", 0.0)
        second_ratio = ranked[1][1] if len(ranked) > 1 else 0.0
        attach = (
            len(ends) > 1
            and with_bins >= args.min_pairs
            and top_ratio >= args.min_ratio * second_ratio
        )
        # The bin of the top group the contig has the most pairs with.
        target = max(
            (b for b in counts if b != UNBINNED and group_of[b] == top),
            key=lambda b: counts[b],
            default="none",
        )
        if attach:
            attached[contig] = target
        rows.append(
            {
                "contig": contig,
                "length": length,
                "pairs_within": within[contig],
                "pairs_with_bins": with_bins,
                "pairs_with_unbinned": counts[UNBINNED],
                "top_group": top,
                "top_bin": target,
                "top_pairs": by_group[top],
                "top_enrichment": f"{top_ratio:.2f}",
                "next_enrichment": f"{second_ratio:.2f}",
                "attached": "yes" if attach else "no",
                "pairs_by_bin": ";".join(f"{b}:{n}" for b, n in counts.most_common()),
            }
        )
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "contacts.tsv").open("w", newline="") as handle:
        fields = list(rows[0]) if rows else ["contig"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with (args.out / "binning.txt").open("w") as handle:
        for contig, bin_name in attached.items():
            handle.write(f"{contig}\t{bin_name}\n")
    print((args.out / "contacts.tsv").read_text(), end="")


# --- scaffold ---------------------------------------------------------------


def scaffold(args: argparse.Namespace) -> None:
    """Each group's contigs (a bin, or a species' own contigs) scaffolded by
    YaHS with the Hi-C pairs whose two ends are on them, from hicstuff's pairs
    file on the whole assembly (the pooled library's split, as plexembler's
    competitive mapping makes it), then each group's scaffolds against its
    reference: QUAST's report, and each nuclear chromosome's share in its best
    scaffold (minimap2)."""
    groups: dict[str, str] = {}
    if args.binning:
        references = {k: Path(v) for k, v in pairs(args.reference).items()}
        names, _ = name_bins(
            args.assembly,
            read_binning(args.binning),
            references,
            args.threads,
            args.out / "naming",
        )
        groups = {
            contig: names[bin_name]
            for contig, bin_name in read_binning(args.binning).items()
        }
    else:  # Each contig's group is its name's prefix: <species>__<contig>.
        groups = {
            name: name.split("__", 1)[0] for name in read_fasta_lengths(args.assembly)
        }
    references = {k: Path(v) for k, v in pairs(args.reference).items()}
    records = read_fasta(args.assembly)
    args.out.mkdir(parents=True, exist_ok=True)
    beds = {}
    for group in sorted(set(groups.values())):
        if group not in references:
            continue
        work = args.out / group
        work.mkdir(exist_ok=True)
        write_fasta(
            {c: s for c, s in records.items() if groups.get(c) == group},
            work / "contigs.fa",
        )
        beds[group] = (work / "hic.bed").open("w")
    with gzip.open(args.pairs, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            read, chrom1, pos1, chrom2, pos2, strand1, strand2 = fields[:7]
            group = groups.get(chrom1)
            if group is None or group != groups.get(chrom2) or group not in beds:
                continue
            out = beds[group]
            for mate, chrom, pos, strand in (
                (1, chrom1, int(pos1), strand1),
                (2, chrom2, int(pos2), strand2),
            ):
                start = pos - 1 if strand == "+" else max(0, pos - args.read_length)
                out.write(
                    f"{chrom}\t{start}\t{start + args.read_length}\t{read}/{mate}\t60\t{strand}\n"
                )
    for handle in beds.values():
        handle.close()
    rows = []
    for group in beds:
        work = args.out / group
        # YaHS reads a BED of pairs: the two mates on consecutive lines, sorted by read name.
        subprocess.run(
            f"sort -k4,4 -S 1G {work / 'hic.bed'} > {work / 'hic.sorted.bed'}",
            shell=True,
            check=True,
        )
        subprocess.run(["samtools", "faidx", str(work / "contigs.fa")], check=True)
        command = [
            "yahs",
            "-o",
            str(work / "yahs"),
            str(work / "contigs.fa"),
            str(work / "hic.sorted.bed"),
        ]
        if args.enzymes:
            command[1:1] = ["-e", args.enzymes]
        subprocess.run(
            command,
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=(work / "yahs.log").open("w"),
        )
        scaffolds = work / "yahs_scaffolds_final.fa"
        row = {
            "group": group,
            **quast_row(
                args.quast.split(),
                scaffolds,
                references[group],
                work / "quast",
                args.threads,
            ),
        }
        row.update(chromosomes_whole(scaffolds, references[group], args.threads))
        rows.append(row)
    with (args.out / "scaffolds.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print((args.out / "scaffolds.tsv").read_text(), end="")


def chromosomes_whole(
    assembly: Path, reference: Path, threads: int, share: float = 0.9
) -> dict[str, str]:
    """The reference's nuclear chromosomes that one sequence of the assembly
    holds whole (its alignments to that one sequence cover ``share`` of the
    chromosome), and the chromosomes some sequence holds with another's."""
    result = subprocess.run(
        ["minimap2", "-x", "asm10", "-t", str(threads), "--secondary=no", str(reference), str(assembly)],
        check=True, capture_output=True, text=True,
    )  # fmt: skip
    lengths = {
        n: v
        for n, v in read_fasta_lengths(reference).items()
        if not n.endswith(("_chrM", "NC_001224.1", "NC_088682.1"))
    }
    covered: dict[tuple[str, str], int] = collections.Counter()
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if int(fields[11]) < 5 or int(fields[10]) < 5000:
            continue
        covered[(fields[5], fields[0])] += int(fields[8]) - int(fields[7])
    whole = []
    holder: dict[str, str] = {}
    for chrom, length in lengths.items():
        best = max(
            ((c, bp) for (r, c), bp in covered.items() if r == chrom),
            key=lambda x: x[1],
            default=(None, 0),
        )
        if best[0] and best[1] >= share * length:
            whole.append(chrom)
            holder[chrom] = best[0]
    joined = collections.Counter(holder.values())
    return {
        "chromosomes": str(len(lengths)),
        "whole_in_one_sequence": str(len(whole)),
        "sharing_a_sequence": str(sum(n for n in joined.values() if n > 1)),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)

    p = commands.add_parser(
        "scaffold",
        help="Each bin (or species) scaffolded by YaHS with its own Hi-C pairs.",
    )
    p.add_argument("--assembly", type=Path, required=True)
    p.add_argument(
        "--pairs",
        type=Path,
        required=True,
        help="hicstuff's pairs file on the assembly",
    )
    p.add_argument(
        "--binning",
        type=Path,
        help="metaTOR's binning.txt; without it, contigs named <species>__<contig>",
    )
    p.add_argument(
        "--reference", action="append", required=True, metavar="SPECIES=FASTA"
    )
    p.add_argument("--enzymes", help="YaHS's -e: the restriction sites, GATC,GANTC")
    p.add_argument("--read-length", type=int, default=150)
    p.add_argument("--quast", default="quast.py")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=scaffold)

    p = commands.add_parser(
        "assign", help="Each pooled read's primary alignment on the meta-assembly."
    )
    p.add_argument("--assembly", type=Path, required=True)
    p.add_argument("--reads", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="reads.tsv.gz")
    p.add_argument("--preset", default="map-ont")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--cigar", action="store_true")
    p.set_defaults(func=assign)

    p = commands.add_parser(
        "evaluate", help="Contigs, bins, species, split and QUAST, against the truth."
    )
    p.add_argument("--assembly", type=Path, required=True)
    p.add_argument("--reads", type=Path, required=True, help="assign's reads.tsv.gz")
    p.add_argument("--origin", type=Path, required=True)
    p.add_argument("--binning", type=Path)
    p.add_argument("--reference", action="append", metavar="SPECIES=FASTA")
    p.add_argument("--baseline", action="append", metavar="SPECIES=FASTA")
    p.add_argument("--quast", help="QUAST's quast.py; without it, no QUAST")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=evaluate)

    p = commands.add_parser(
        "split", help="Each bin's reads, the bin named after its closest reference."
    )
    p.add_argument("--assembly", type=Path, required=True)
    p.add_argument("--reads", type=Path, required=True, help="assign's reads.tsv.gz")
    p.add_argument("--pool", type=Path, required=True, help="the pooled reads")
    p.add_argument("--binning", type=Path, required=True)
    p.add_argument(
        "--reference", action="append", required=True, metavar="SPECIES=FASTA"
    )
    p.add_argument("--min-mapq", type=int, default=0)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=split)

    p = commands.add_parser(
        "contacts",
        help="The unbinned contigs given to the bin their Hi-C pairs touch most.",
    )
    p.add_argument("--assembly", type=Path, required=True)
    p.add_argument(
        "--pairs",
        type=Path,
        required=True,
        help="hicstuff's pairs file on the assembly",
    )
    p.add_argument("--binning", type=Path, required=True)
    p.add_argument(
        "--reference",
        action="append",
        metavar="SPECIES=FASTA",
        help="the bins named as split names them, the bins of one name as one",
    )
    p.add_argument("--min-pairs", type=int, default=20)
    p.add_argument("--min-ratio", type=float, default=2.0)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=contacts)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
