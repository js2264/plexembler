"""A species' expression tables: counts and TPM, genes by RNA-seq libraries.

featureCounts counts each species' read pairs of each pooled RNA-seq library
on its genes (``plexembler split --type rnaseq`` gave it only its own pairs).
``plexembler expression`` reads its table and writes the species' tables
(docs/plan.md, M5):

- ``<species>.counts.tsv``: each gene's pairs in each library, a column per
  library named ``<condition>_<replicate>`` (``--label``), after the gene's
  length (its exons', without overlaps, as featureCounts measures it);
- ``<species>.tpm.tsv``: transcripts per million, within the species: each
  gene's pairs over its length, as a share of the library's sum, times a
  million. Or, with ``--salmon``, Salmon's, on the pooled library: its
  quantification of the pool's transcripts, every species' genome as decoy,
  shares a read that two species' genes could both explain by its EM, where
  the split leaves it out; each gene's TPM (``quant.genes.sf``), as a share of
  its species' genes', times a million;
- ``<species>.ambiguous.tsv``, with ``--salmon``: each gene's share of the
  reads it could explain that another species' transcripts could explain too
  (Salmon's equivalence classes, ``--dumpEq``), a column per library; ``NA``
  for a gene no read was compatible with;
- a MultiQC table: each library's pairs on genes, and its genes detected.

A transcript's species is its name's first word (``<species>_<gene>-T<n>``, as
``plexembler genes`` names them), and its gene, its name before ``-T<n>``.
"""

from __future__ import annotations

import gzip
import logging
import re
from dataclasses import dataclass
from pathlib import Path

logger = logging.getLogger(__name__)


@dataclass
class Table:
    """A species' counts: genes, their lengths, and a column per library."""

    genes: list[str]
    lengths: list[int]
    libraries: list[str]
    counts: list[list[int]]

    def tpm(self) -> list[list[float]]:
        """Each gene's TPM in each library."""
        columns = []
        for index in range(len(self.libraries)):
            rates = [
                row[index] / length if length else 0.0
                for row, length in zip(self.counts, self.lengths, strict=True)
            ]
            total = sum(rates)
            columns.append([1e6 * rate / total if total else 0.0 for rate in rates])
        return [list(row) for row in zip(*columns, strict=True)] if columns else []


def library_of(column: str, species: str) -> str:
    """A featureCounts column's library: ``<species>.<library>.bam``, its path
    left out."""
    name = column.rsplit("/", 1)[-1]
    if name.endswith(".bam"):
        name = name[: -len(".bam")]
    if name.startswith(f"{species}."):
        name = name[len(species) + 1 :]
    return name


def read_featurecounts(path: Path, species: str, labels: dict[str, str]) -> Table:
    """featureCounts' table: its genes, their lengths and each library's counts.

    Raises
    ------
    ValueError
        When the table is not featureCounts', or two libraries share a label.
    """
    with path.open(encoding="utf-8") as handle:
        lines = [
            line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")
        ]
    if not lines or lines[0][:6] != [
        "Geneid",
        "Chr",
        "Start",
        "End",
        "Strand",
        "Length",
    ]:
        raise ValueError(f"{path}: not a featureCounts table")
    libraries = [library_of(column, species) for column in lines[0][6:]]
    named = [labels.get(library, library) for library in libraries]
    if len(set(named)) != len(named):
        raise ValueError(f"{path}: two libraries named the same: {', '.join(named)}")
    genes, lengths, counts = [], [], []
    for row in lines[1:]:
        genes.append(row[0])
        lengths.append(int(row[5]))
        counts.append([int(value) for value in row[6:]])
    return Table(genes, lengths, named, counts)


#: A transcript's name: its gene, then ``-T<n>``.
TRANSCRIPT = re.compile(r"^(?P<gene>.+)-T\d+$")


def gene_of(transcript: str) -> str:
    """A transcript's gene: its name before ``-T<n>``, or its name."""
    found = TRANSCRIPT.match(transcript)
    return found.group("gene") if found else transcript


def species_of(name: str) -> str:
    """A gene's or a transcript's species: its name's first word."""
    return name.split("_", 1)[0]


def read_salmon_tpm(folder: Path, species: str) -> dict[str, float]:
    """A library's TPM of a species' genes (Salmon's ``quant.genes.sf``), as a
    share of the species' genes', times a million."""
    path = folder / "quant.genes.sf"
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if header[:1] != ["Name"] or "TPM" not in header:
            raise ValueError(f"{path}: not Salmon's quant.genes.sf")
        column = header.index("TPM")
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
    own = {r[0]: float(r[column]) for r in rows if species_of(r[0]) == species}
    total = sum(own.values())
    return {gene: 1e6 * value / total if total else 0.0 for gene, value in own.items()}


def read_ambiguous(folder: Path, species: str) -> dict[str, float]:
    """Each of a species' genes' share of its compatible reads that another
    species' transcripts could explain too, from Salmon's equivalence classes
    (``aux_info/eq_classes.txt``, gzipped or not)."""
    plain = folder / "aux_info" / "eq_classes.txt"
    path = plain if plain.exists() else plain.with_name("eq_classes.txt.gz")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        transcripts, classes = int(handle.readline()), int(handle.readline())
        names = [handle.readline().strip() for _ in range(transcripts)]
        genes = [gene_of(n) for n in names]
        kinds = [species_of(n) for n in names]
        compatible: dict[str, int] = {}
        shared: dict[str, int] = {}
        for _ in range(classes):
            fields = handle.readline().split()
            size = int(fields[0])
            members = [int(i) for i in fields[1 : 1 + size]]
            count = int(fields[-1])
            mixed = len({kinds[i] for i in members}) > 1
            for gene in {genes[i] for i in members if kinds[i] == species}:
                compatible[gene] = compatible.get(gene, 0) + count
                if mixed:
                    shared[gene] = shared.get(gene, 0) + count
    return {
        gene: shared.get(gene, 0) / total for gene, total in compatible.items() if total
    }


def with_salmon(
    table: Table, folders: dict[str, Path], species: str
) -> tuple[list[list[float]], list[list[float | None]]]:
    """Each gene's TPM in each library, Salmon's, and its share of reads
    shared with another species; a library without Salmon's folder keeps the
    counts' TPM, and no share."""
    counted = table.tpm()
    tpm: list[list[float]] = [list(row) for row in counted]
    ambiguous: list[list[float | None]] = [
        [None] * len(table.libraries) for _ in table.genes
    ]
    for index, library in enumerate(table.libraries):
        if library not in folders:
            continue
        salmon = read_salmon_tpm(folders[library], species)
        shares = read_ambiguous(folders[library], species)
        for row, gene in enumerate(table.genes):
            tpm[row][index] = salmon.get(gene, 0.0)
            ambiguous[row][index] = shares.get(gene)
    return tpm, ambiguous


def write_outputs(
    table: Table,
    outdir: Path,
    species: str,
    min_count: int = 10,
    salmon: dict[str, Path] | None = None,
) -> None:
    """The counts, the TPM (Salmon's, with ``salmon``, each library's folder
    by its label), the shares of reads shared with another species, and the
    MultiQC table."""
    outdir.mkdir(parents=True, exist_ok=True)
    header = "\t".join(table.libraries)
    with (outdir / f"{species}.counts.tsv").open("w", encoding="utf-8") as sink:
        sink.write(f"gene\tlength_bp\t{header}\n")
        for gene, length, row in zip(
            table.genes, table.lengths, table.counts, strict=True
        ):
            sink.write(f"{gene}\t{length}\t" + "\t".join(map(str, row)) + "\n")
    tpm, ambiguous = with_salmon(table, salmon or {}, species)
    with (outdir / f"{species}.tpm.tsv").open("w", encoding="utf-8") as sink:
        sink.write(f"gene\t{header}\n")
        for gene, row in zip(table.genes, tpm, strict=True):
            sink.write(f"{gene}\t" + "\t".join(f"{v:.3f}" for v in row) + "\n")
    if salmon:
        with (outdir / f"{species}.ambiguous.tsv").open("w", encoding="utf-8") as sink:
            sink.write(f"gene\t{header}\n")
            for gene, row in zip(table.genes, ambiguous, strict=True):
                cells = ["NA" if v is None else f"{v:.3f}" for v in row]
                sink.write(f"{gene}\t" + "\t".join(cells) + "\n")
    lines = [
        "# id: plexembler_expression",
        "# section_name: Expression",
        "# description: each species' read pairs on its genes in each pooled RNA-seq "
        f"library, and its genes with {min_count} pairs or more (plexembler expression)",
        "# plot_type: table",
        "Sample\tPairs on genes\tGenes detected\tGenes",
    ]
    for index, library in enumerate(table.libraries):
        column = [row[index] for row in table.counts]
        detected = sum(value >= min_count for value in column)
        lines.append(f"{species}_{library}\t{sum(column)}\t{detected}\t{len(column)}")
    (outdir / f"{species}.expression_mqc.tsv").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    for index, library in enumerate(table.libraries):
        logger.info(
            "%s: %d pairs on %d genes",
            library,
            sum(row[index] for row in table.counts),
            len(table.genes),
        )
