"""A run on the real pool, each species' genome against its reference.

Reads a run of the pipeline on the pool that download.sh and prepare.py make
(docs/real-runs.md), and measures each species with benchmarks/evaluate.py's
functions. Of each assembly (the genome; the contigs it was scaffolded from,
polished with the short reads; each candidate's contigs, polished with the
nanopore reads alone; and any other given): QUAST's misassemblies, between
pieces over 10 kb each, each placed on the reference (in a centromere, at a
chromosome's end, or inside); its mismatches and indels per 100 kb; each
reference chromosome's best sequence. Of the genome: BUSCO, against BUSCO on
the reference; Merqury's QV, whole and of the nuclear sequences; the
reference's nuclear CDS found among the predicted ones (95 % identity over
80 % of the reference's CDS). And the pool's split, read by read: each pooled
read is named after its run, so each species' share of the pairs it was given
is known.

    python3 -I compare.py --data <data> --run <run> --out <folder> \\
        --quast "apptainer exec quast.sif quast.py" \\
        --minimap2 "apptainer exec quast.sif minimap2" \\
        --busco "apptainer exec busco.sif busco" --busco-db busco_downloads \\
        --samtools "apptainer exec plexembler.sif samtools"

<data> holds download.sh's refs/ and prepare.py's pool/; <run> the pipeline's
results/ (--outdir results) and work/. Writes <folder>/summary.json and
<folder>/summary.md; QUAST's and BUSCO's reports stay in <folder>/<species>/,
and are reused when the command runs again.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import shlex
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import evaluate  # benchmarks/evaluate.py

#: Each species' reference, BUSCO lineage, and how far from a chromosome's end
#: a breakpoint counts as at its end: S. pombe's subtelomeres and chrIII's rDNA
#: arrays run longer than S. cerevisiae's Y' elements.
SPECIES = {
    "Spom": {"reference": "GCF_000002945.2_ASM294v3", "lineage": "ascomycota_odb12", "end": 100_000},
    "Scer": {"reference": "GCF_000146045.2_R64", "lineage": "saccharomycetes_odb12", "end": 30_000},
}  # fmt: skip
#: S. pombe's centromeres on ASM294v3 (PomBase), which its RefSeq annotation
#: does not give; S. cerevisiae's are read from R64's.
CENTROMERES = {
    "NC_003424.3": (3_753_687, 3_789_421),
    "NC_003423.3": (1_602_264, 1_644_747),
    "NC_003421.2": (1_070_904, 1_137_003),
}
#: How far from a centromere a breakpoint counts as in it.
CENTROMERE_FLANK = 20_000
#: The k of Merqury's k-mers: the pipeline's --kmer_size.
KMER_SIZE = 21
#: Each pooled library's runs: a read's name starts with its run's accession.
RUNS = {
    "hic": {"Spom": "SRR12692583", "Scer": "SRR5077811"},
    "wgs": {"Spom": "SRR13602373", "Scer": "SRR37344480"},
    "rna-wt-1": {"Spom": "SRR35259339", "Scer": "SRR20139750"},
    "rna-wt-2": {"Spom": "SRR35259338", "Scer": "SRR20139749"},
}
#: provenance.tsv's library names, the samplesheet's.
LIBRARY = {"hic": "hic", "wgs": "wgs", "rna_wt_1": "rna-wt-1", "rna_wt_2": "rna-wt-2"}
#: A line of QUAST's contigs report: reference start and end, contig start and
#: end (reversed on the reverse strand), reference and contig.
ALIGNMENT = re.compile(
    r"Real Alignment \d+: (\d+) (\d+) \| (\d+) (\d+) \| \d+ \d+ \| [\d.]+ \| (\S+) (\S+)"
)


def assembly_report(path: Path) -> tuple[dict[str, tuple[str, int]], set[str]]:
    """Each RefSeq accession's chromosome name and length; the organelles'."""
    names, organelles = {}, set()
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        names[fields[6]] = (fields[0], int(fields[8]))
        if fields[3] == "Mitochondrion":
            organelles.add(fields[6])
    return names, organelles


def centromeres(gff: Path) -> dict[str, tuple[int, int]]:
    """The reference's centromeres: CENTROMERES, and its annotation's (each
    centromere's whole span, its elements included)."""
    found = dict(CENTROMERES)
    if gff.exists():
        with gzip.open(gff, "rt") as handle:
            for line in handle:
                fields = line.split("\t")
                if len(fields) > 4 and fields[2] == "centromere":
                    start, end = int(fields[3]), int(fields[4])
                    known = found.get(fields[0], (start, end))
                    found[fields[0]] = (min(known[0], start), max(known[1], end))
    return found


def quast_tsv(folder: Path) -> dict[str, str]:
    """QUAST's report.tsv, its measure's name to the assembly's value."""
    with (folder / "report.tsv").open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        return {row[0]: row[1] for row in rows if len(row) > 1}


def breakpoints(folder: Path) -> list[dict]:
    """QUAST's extensive misassemblies: their kind, sequence, and each side's
    position on the reference (the end of the alignment before, the start of
    the one after, along the sequence)."""
    found = []
    for stdout in sorted(folder.glob("contigs_reports/contigs_report_*.stdout")):
        lines = stdout.read_text().splitlines()
        for i, line in enumerate(lines):
            if "Extensive misassembly" not in line:
                continue
            kind = re.search(r"\((.*?)(, inconsistency.*)?\)", line)[1]
            before = next(m for m in map(ALIGNMENT.search, reversed(lines[:i])) if m)
            after = next(m for m in map(ALIGNMENT.search, lines[i + 1 :]) if m)
            sides = []
            for match, is_before in ((before, True), (after, False)):
                start, end = int(match[1]), int(match[2])
                forward = int(match[3]) < int(match[4])
                sides.append((match[5], end if forward == is_before else start))
            found.append({"kind": kind, "sequence": before[6], "sides": sides})
    return found


def place(
    side: tuple[str, int],
    names: dict[str, tuple[str, int]],
    centres: dict[str, tuple[int, int]],
    end_zone: int,
) -> str:
    """Where a breakpoint falls: chrN centromere, chrN end, or chrN inside."""
    accession, position = side
    name, length = names.get(accession, (accession, 0))
    start, end = centres.get(accession, (-1, -1))
    if start >= 0 and start - CENTROMERE_FLANK <= position <= end + CENTROMERE_FLANK:
        return f"chr{name} centromere"
    if position <= end_zone or position >= length - end_zone:
        return f"chr{name} end"
    return f"chr{name} inside"


def judged(
    assembly: Path,
    reference: Path,
    work: Path,
    tools: dict[str, list[str]],
    names: dict[str, tuple[str, int]],
    organelles: set[str],
    centres: dict[str, tuple[int, int]],
    end_zone: int,
) -> dict:
    """An assembly's misassemblies, errors and chromosomes against its
    reference, QUAST's reports kept in ``work``; a reference sequence that no
    sequence of the assembly aligns to, with no sequence."""
    work.mkdir(parents=True, exist_ok=True)
    misassembled = work / f"quast_{reference.stem}"
    if not (misassembled / "report.tsv").exists():
        evaluate.quast_misassemblies(tools["quast"], assembly, reference, work)
    errors = work / "errors"
    if not (errors / "report.tsv").exists():
        evaluate.quast_errors(tools["quast"], assembly, reference, errors)
    report = quast_tsv(errors)
    mismatches = float(report.get("# mismatches per 100 kbp", 0))
    indels = float(report.get("# indels per 100 kbp", 0))
    found = breakpoints(misassembled)
    for breakpoint in found:
        breakpoint["where"] = [
            place(side, names, centres, end_zone) for side in breakpoint["sides"]
        ]
    cover = evaluate.chromosome_cover(tools["minimap2"], assembly, reference, work)
    chromosomes = []
    for accession, (name, _) in names.items():
        sequence, share, whole, missed = cover.get(
            accession, (None, 0.0, False, "all of it")
        )
        chromosomes.append(
            {
                "name": name,
                "accession": accession,
                "organelle": accession in organelles,
                "sequence": sequence,
                "share": share,
                "end_to_end": whole,
                "missed": missed,
            }
        )
    return {
        "path": str(assembly),
        "sequences": int(report.get("# contigs", 0)),
        "length": int(report.get("Total length", 0)),
        "misassemblies": int(quast_tsv(misassembled).get("# misassemblies", 0)),
        "breakpoints": found,
        "mismatches_per_100kb": mismatches,
        "indels_per_100kb": indels,
        "qv": evaluate.phred((mismatches + indels) / 1e5),
        "genome_fraction": float(report.get("Genome fraction (%)", 0)),
        "nga50": report.get("NGA50", "-"),
        "chromosomes": chromosomes,
    }


def merqury(folder: Path, species: str) -> dict:
    """The genome's QV with the WGS k-mers: whole, and of its nuclear sequences
    (Merqury's formula over their k-mers together)."""
    whole = (folder / f"{species}.genome.wgs.qv").read_text().split("\t")
    missing = total = 0
    per_sequence = folder / f"{species}.genome.wgs.{species}.qv"
    for line in per_sequence.read_text().splitlines():
        name, errors, kmers = line.split("\t")[:3]
        if not name.endswith("_chrM"):
            missing, total = missing + int(errors), total + int(kmers)
    rate = 1 - (1 - missing / total) ** (1 / KMER_SIZE) if total else None
    return {
        "qv": float(whole[3]),
        "nuclear_qv": evaluate.phred(rate) if total else None,
    }


def genes(
    annotation: Path,
    species: str,
    reference_cds: Path,
    organelles: set[str],
    work: Path,
    minimap2: list[str],
) -> dict:
    """The reference's nuclear CDS, pseudogenes left out, found among the
    predicted ones."""
    cds = work / "reference.cds.fa"
    cds.write_bytes(gzip.decompress(reference_cds.read_bytes()))
    headers = re.findall(r"^>(\S+)(.*)$", cds.read_text(), re.MULTILINE)
    organelle = {
        name
        for name, _ in headers
        if any(name.startswith(f"lcl|{accession}_") for accession in organelles)
    }
    nuclear = [
        name
        for name, rest in headers
        if "pseudo=true" not in rest and name not in organelle
    ]
    matches = evaluate.cds_matches(
        minimap2, annotation / f"{species}.cds.fna.gz", cds, work
    )
    found = {
        match["reference"]
        for match in matches
        if match["identity"] >= 0.95 and match["reference_cover"] >= 0.8
    }
    table = annotation / f"{species}.genes.tsv"
    return {
        "predicted": len(table.read_text().splitlines()) - 1,
        "reference_nuclear": len(nuclear),
        "found": sum(name in found for name in nuclear),
        "pseudogenes_left_out": sum("pseudo=true" in rest for _, rest in headers),
        "organelle_left_out": len(organelle),
    }


def read_runs(path: Path) -> dict[str, int]:
    """A FASTQ file's reads, by the run their name starts with."""
    counts: dict[str, int] = {}
    with gzip.open(path, "rt") as handle:
        for i, line in enumerate(handle):
            if i % 4 == 0:
                run = line[1:].split(".", 1)[0]
                counts[run] = counts.get(run, 0) + 1
    return counts


def bam_runs(samtools: list[str], path: Path) -> dict[str, int]:
    """A BAM's first mates, primary alignments, by run."""
    counts: dict[str, int] = {}
    output = subprocess.run(
        [*samtools, "view", "-f", "64", "-F", "0x900", str(path)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    for line in output.splitlines():
        run = line.split("\t", 1)[0].split(".", 1)[0]
        counts[run] = counts.get(run, 0) + 1
    return counts


def split_files(run: Path) -> list[tuple[str, Path]]:
    """Each split's first mates, with its stage: published (--save_split_reads),
    or in the work folder, found through the run's last trace."""
    published = sorted(run.glob("results/pools/*/deconvolution/*/reads/*_R1.fastq.gz"))
    if published:
        return [(path.parent.parent.name, path) for path in published]
    found = []
    trace = sorted(run.glob("results/pipeline_info/execution_trace_*.txt"))[-1]
    with trace.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if ":PLEXEMBLER_SPLIT (" not in row["name"] or row["status"] not in (
                "COMPLETED",
                "CACHED",
            ):
                continue
            stage = (
                "screened" if "POOL_DECONVOLVE_SCREENED:" in row["name"] else "contigs"
            )
            folders = sorted(run.glob(f"work/{row['hash']}*"))
            if folders:
                found += [
                    (stage, path) for path in sorted(folders[0].glob("*_R1.fastq.gz"))
                ]
    return found


def split(run: Path, provenance: Path, samtools: list[str]) -> list[dict]:
    """Each species' split pairs of each library and stage, by the run they
    came from; and the RNA-seq pairs STAR aligned to each species."""
    with provenance.open(newline="") as handle:
        given = {
            (row["species"], LIBRARY[row["library"]]): int(row["reads_or_pairs"])
            for row in csv.DictReader(handle, delimiter="\t")
            if row["library"] in LIBRARY
        }
    rows = []
    for stage, path in split_files(run):
        species, rest = path.name.removesuffix("_R1.fastq.gz").split(".", 1)
        rows.append(
            {
                "stage": stage,
                "species": species,
                "library": rest.removesuffix(".holdout"),
                "holdout": rest.endswith(".holdout"),
                "counts": read_runs(path),
            }
        )
    for bam in sorted(run.glob("results/species/*/rnaseq/*.bam")):
        species, library = bam.name.removesuffix(".bam").split(".", 1)
        rows.append(
            {
                "stage": "rnaseq",
                "species": species,
                "library": library,
                "holdout": False,
                "counts": bam_runs(samtools, bam),
            }
        )
    for row in rows:
        own = RUNS.get(row["library"], {}).get(row["species"])
        row["own"] = row["counts"].get(own, 0)
        row["total"] = sum(row["counts"].values())
        row["given"] = given.get((row["species"], row["library"]))
    return rows


def number(value: float | None, digits: int = 1) -> str:
    return "-" if value is None else f"{value:.{digits}f}"


def markdown(summary: dict) -> str:
    """The summary's tables, as docs/real-runs.md gives them."""
    lines = [
        "| Assembly | Sequences | Misassemblies (> 10 kb) | Mismatches + indels"
        " per 100 kb | Genome fraction | NGA50 |",
        "|---|---|---|---|---|---|",
    ]
    for species, found in summary["species"].items():
        for label, a in found["assemblies"].items():
            mismatches, indels = a["mismatches_per_100kb"], a["indels_per_100kb"]
            lines.append(
                f"| {species} {label} | {a['sequences']} | {a['misassemblies']}"
                f" | {mismatches:.1f} + {indels:.1f} = {mismatches + indels:.1f}"
                f" (QV {a['qv']:.1f}) | {a['genome_fraction']:.2f} % | {a['nga50']} |"
            )
    lines += [
        "",
        "| Genome | Nuclear chromosomes end to end | The others | Mitochondrion"
        " | BUSCO genome / reference / proteins | Merqury QV (nuclear)"
        " | Reference CDS found |",
        "|---|---|---|---|---|---|---|",
    ]
    for species, found in summary["species"].items():
        chromosomes = found["assemblies"]["genome"]["chromosomes"]
        nuclear = [c for c in chromosomes if not c["organelle"]]
        others = ", ".join(
            f"chr{c['name']} {100 * c['share']:.1f} %"
            for c in nuclear
            if not c["end_to_end"]
        )
        organelles = ", ".join(
            "end to end"
            if c["end_to_end"]
            else f"{100 * c['share']:.1f} %"
            if c["sequence"]
            else "not assembled"
            for c in chromosomes
            if c["organelle"]
        )
        whole = sum(c["end_to_end"] for c in nuclear)
        busco, qv, gene = found["busco"], found["merqury"], found["genes"]
        share = 100 * gene["found"] / gene["reference_nuclear"]
        lines.append(
            f"| {species} | {whole} of {len(nuclear)} | {others or '-'}"
            f" | {organelles or '-'}"
            f" | {number(busco['genome'])} / {number(busco['reference'])}"
            f" / {number(busco['proteins'])} %"
            f" | {qv['qv']:.1f} ({number(qv['nuclear_qv'])})"
            f" | {gene['found']:,} of {gene['reference_nuclear']:,} ({share:.1f} %) |"
        )
    lines += [
        "",
        "| Stage | Species | Library | Pairs given | Assigned, held out included"
        " | Its own |",
        "|---|---|---|---|---|---|",
    ]
    split: dict[tuple[str, str, str], dict] = {}
    for row in summary["split"]:
        key = (row["stage"], row["species"], row["library"])
        group = split.setdefault(key, {"total": 0, "own": 0, "given": row["given"]})
        group["total"] += row["total"]
        group["own"] += row["own"]
    for (stage, species, library), group in split.items():
        given, total = group["given"], group["total"]
        assigned = f"{total:,}" + (f" ({100 * total / given:.1f} %)" if given else "")
        own = 100 * group["own"] / total if total else 0
        lines.append(
            f"| {stage} | {species} | {library} | {given or 0:,} | {assigned}"
            f" | {own:.3f} % |"
        )
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--data", type=Path, required=True, help="download.sh's folder: refs/, pool/"
    )
    parser.add_argument(
        "--run", type=Path, required=True, help="the run's folder: results/, work/"
    )
    parser.add_argument("--out", type=Path, required=True, help="the reports' folder")
    parser.add_argument("--quast", default="quast.py", help="QUAST's command")
    parser.add_argument("--minimap2", default="minimap2", help="minimap2's command")
    parser.add_argument("--busco", default="busco", help="BUSCO's command")
    parser.add_argument("--busco-db", type=Path, help="BUSCO's lineages, downloaded")
    parser.add_argument("--samtools", default="samtools", help="samtools' command")
    parser.add_argument(
        "--assembly",
        action="append",
        default=[],
        metavar="SPECIES:LABEL=PATH",
        help="another assembly to measure, beside the run's (repeatable)",
    )
    args = parser.parse_args()
    tools = {
        name: shlex.split(getattr(args, name))
        for name in ("quast", "minimap2", "busco", "samtools")
    }
    extra: dict[str, dict[str, Path]] = {}
    for given in args.assembly:
        species, _, rest = given.partition(":")
        label, _, path = rest.partition("=")
        extra.setdefault(species, {})[label] = Path(path)
    refs = args.data / "refs"
    summary: dict = {"species": {}}
    for species, info in SPECIES.items():
        print(f"== {species}", flush=True)
        reference = refs / f"{info['reference']}_genomic.fna.gz"
        names, organelles = assembly_report(
            refs / f"{info['reference']}_assembly_report.txt"
        )
        centres = centromeres(refs / f"{info['reference']}_genomic.gff.gz")
        results = args.run / "results" / "species" / species
        work = args.out / species
        work.mkdir(parents=True, exist_ok=True)
        assemblies = {
            "genome": results / "genome" / f"{species}.fa.gz",
            "contigs": results / "polish" / f"{species}.polish.fa.gz",
            **{
                path.parent.name: path
                for path in sorted(
                    results.glob(f"candidates/assembly/*/{species}.*.polished.fa.gz")
                )
            },
            **extra.get(species, {}),
        }
        found: dict = {"reference": info["reference"], "assemblies": {}}
        for label, assembly in assemblies.items():
            print(f"   {label}: {assembly}", flush=True)
            found["assemblies"][label] = judged(
                assembly,
                reference,
                work / label,
                tools,
                names,
                organelles,
                centres,
                info["end"],
            )
        plain = work / f"{info['reference']}_genomic.fna"
        if not plain.exists():
            plain.write_bytes(gzip.decompress(reference.read_bytes()))
        found["busco"] = {
            "lineage": info["lineage"],
            "genome": evaluate.busco_summary(
                results / "genome" / "qc" / "busco", "short_summary*.txt"
            ),
            "proteins": evaluate.busco_summary(
                results / "annotation" / "qc" / "busco", "short_summary*.txt"
            ),
            "reference": evaluate.reference_busco(
                tools["busco"], plain, info["lineage"], args.busco_db, work
            ),
        }
        found["merqury"] = merqury(results / "genome" / "qc" / "merqury", species)
        found["genes"] = genes(
            results / "annotation",
            species,
            refs / f"{info['reference']}_cds_from_genomic.fna.gz",
            organelles,
            work,
            tools["minimap2"],
        )
        summary["species"][species] = found
    print("== split", flush=True)
    summary["split"] = split(
        args.run, args.data / "pool" / "provenance.tsv", tools["samtools"]
    )
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1))
    (args.out / "summary.md").write_text(markdown(summary))
    print(f"written: {args.out / 'summary.md'}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
