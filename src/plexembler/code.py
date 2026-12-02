"""A species' genetic code, inferred from its genome: Codetta's, as NCBI's table.

Codetta (Shulgina and Eddy 2021) aligns a genome to a database of protein
profile HMMs (Pfam) and infers, for each of the 64 codons, the amino acid its
aligned positions are, or ``?`` where it cannot tell (stop codons among them).
``plexembler code`` reads Codetta's output and names NCBI's translation table
its inference fits (docs/plan.md, M4):

- each table's disagreements: the codons Codetta gave an amino acid that the
  table translates otherwise, a stop included;
- the table kept, the one with the fewest; on a tie, the one the samplesheet
  gives when it is one of them, else the lowest number (table 1 before 11,
  whose amino acids are the same);
- and the verdict, against the samplesheet's ``genetic_code``: ``inferred``
  when it gives none (the table kept is the species' code), ``agrees``, or
  ``differs`` (the given code is kept, and the log warns).

It writes ``<prefix>.genetic_code.tsv``, one row: the inference, the table
kept, its disagreements, the code given and the verdict.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

from .genes import _CODONS, _TABLES

logger = logging.getLogger(__name__)

#: The line before Codetta's inference, in its output file.
_FINAL = "# Final genetic code inference"


def read_codetta(path: Path) -> str:
    """Codetta's inference: 64 letters, its codons in TCAG order, ``?`` for
    a codon it could not tell.

    Raises
    ------
    ValueError
        When the file holds no inference.
    """
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines()]
    for index, line in enumerate(lines):
        if line == _FINAL and index + 1 < len(lines):
            inferred = lines[index + 1].upper()
            if len(inferred) == len(_CODONS) and set(inferred) <= set(
                "ACDEFGHIKLMNPQRSTVWY?"
            ):
                return inferred
    raise ValueError(f"{path}: no genetic code inference of Codetta's in it")


def disagreements(inferred: str, table: int) -> list[str]:
    """The codons whose amino acid Codetta inferred and the table translates
    otherwise (a stop included), each as ``CTG:L>S``: the table's, Codetta's."""
    return [
        f"{codon}:{expected}>{found}"
        for codon, expected, found in zip(
            _CODONS, _TABLES[table], inferred, strict=True
        )
        if found != "?" and found != expected
    ]


@dataclass(frozen=True)
class Code:
    """The table an inference fits, its disagreements, the code given and the
    verdict."""

    inferred: str
    table: int
    disagreements: list[str]
    given: int | None

    @property
    def verdict(self) -> str:
        if self.given is None:
            return "inferred"
        return "agrees" if self.given == self.table else "differs"

    @property
    def used(self) -> int:
        """The code the genes are translated with: the one given, or inferred."""
        return self.given if self.given is not None else self.table


def fit(inferred: str, given: int | None = None) -> Code:
    """The table with the fewest disagreements; on a tie, the one given, or the
    lowest number."""
    counts = {table: disagreements(inferred, table) for table in sorted(_TABLES)}
    fewest = min(len(found) for found in counts.values())
    tied = [table for table, found in counts.items() if len(found) == fewest]
    table = given if given in tied else tied[0]
    return Code(inferred, table, counts[table], given)


def write_table(code: Code, outdir: Path, prefix: str) -> Path:
    """``<prefix>.genetic_code.tsv``: the inference and the table it fits."""
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / f"{prefix}.genetic_code.tsv"
    with path.open("w", encoding="ascii") as sink:
        sink.write("species\tinferred\ttable\tdisagreements\tgiven\tverdict\tused\n")
        sink.write(
            f"{prefix}\t{code.inferred}\t{code.table}\t"
            f"{','.join(code.disagreements) or 'none'}\t"
            f"{'NA' if code.given is None else code.given}\t{code.verdict}\t{code.used}\n"
        )
    return path


def infer(codetta: Path, outdir: Path, prefix: str, given: int | None = None) -> Code:
    """Read Codetta's output, name its table, write the table, and warn when it
    differs from the code given."""
    code = fit(read_codetta(codetta), given)
    write_table(code, outdir, prefix)
    unknown = code.inferred.count("?")
    logger.info(
        "%s: Codetta's code fits NCBI's table %d (%d codons it could not tell, "
        "%d disagreements: %s)",
        prefix,
        code.table,
        unknown,
        len(code.disagreements),
        ", ".join(code.disagreements) or "none",
    )
    if code.verdict == "differs":
        logger.warning(
            "%s: the genetic code given is table %d, but its genome fits table %d "
            "(%s); its genes are translated with table %d, as given",
            prefix,
            code.given,
            code.table,
            ", ".join(disagreements(code.inferred, code.used)) or "no disagreement",
            code.used,
        )
    return code
