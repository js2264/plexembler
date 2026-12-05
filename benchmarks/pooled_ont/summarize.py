"""The report's tables, from every run of a runs folder (run_mix.sh's):
binning, assembly quality against each species' own reads, the reads' split,
and what each step cost.

    python3 -I summarize.py <runs folder> [run ...] > tables.md
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ASSEMBLERS = {"metaflye": "metaFlye", "flye": "Flye (pool)", "myloasm": "myloasm", "metamdbg": "metaMDBG"}


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def depths(run: Path) -> dict[str, str]:
    return {row["species"]: row["depth_drawn"] for row in read_tsv(run / "mix" / "mix.tsv")}


def times(run: Path) -> dict[str, tuple[int, float, int]]:
    out = {}
    path = run / "logs" / "times.tsv"
    if path.exists():
        for line in path.read_text().splitlines():
            name, seconds, peak, status = line.split("\t")
            out[name] = (int(seconds), float(peak), int(status))
    return out


def kb(value: str) -> str:
    try:
        return f"{int(value) / 1000:,.0f}"
    except ValueError:
        return value


def unbinned(row: dict) -> str:
    """A species' unbinned contigs: how many, and their kb."""
    if not row["unbinned"]:
        return "none"
    items = [item.split(":") for item in row["unbinned"].split(";")]
    sizes = ", ".join(f"{int(size) / 1000:.0f}" for _, size in items[:4])
    more = f" +{len(items) - 4}" if len(items) > 4 else ""
    return f"{len(items)} ({sizes}{more} kb)"


def main() -> None:
    root = Path(sys.argv[1])
    names = sys.argv[2:] or sorted(p.name for p in root.iterdir() if (p / "eval").is_dir())
    runs = [root / n for n in names]

    print("## Binning\n")
    print("| Run | Depths (x) | Assembler | Contigs | Bins | Species: completeness / contamination (%) | Unbinned contigs |")
    print("|---|---|---|---|---|---|---|")
    for run in runs:
        d = depths(run)
        for key, label in ASSEMBLERS.items():
            path = run / "eval" / key / "summary.json"
            if not path.exists():
                continue
            s = json.loads(path.read_text())
            per = "; ".join(
                f"{r['species']} {float(r['completeness']):.1f} / {float(r['contamination']):.2f}"
                if r["completeness"] != "NA" and r["contamination"] != "NA"
                else f"{r['species']} no bin"
                for r in s["species"]
            )
            loose = "; ".join(f"{r['species']} {unbinned(r)}" for r in s["species"] if r["unbinned"])
            chimeric = f" chimeric: {', '.join(s['chimeric_contigs'])}" if s["chimeric_contigs"] else ""
            depth_text = ", ".join(f"{k} {v}" for k, v in d.items())
            print(
                f"| {run.name} | {depth_text} | {label} | {s['contigs']} | {s['bins']} | {per} | "
                f"{loose or 'none'}{chimeric} |"
            )

    print("\n## Each species' assembly: its bin of the pooled assembly, against its own reads assembled apart\n")
    print("| Run | Species | Depth (x) | Assembly | Sequences | Genome fraction (%) | NGA50 (kb) | Misassemblies | Errors per 100 kb |")
    print("|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        d = depths(run)
        seen = set()
        for key, label in ASSEMBLERS.items():
            for row in read_tsv(run / "eval" / key / "quast.tsv"):
                if row["assembly"] == "pooled: all its contigs":
                    name = f"{label}, all its contigs"
                elif row["assembly"] == "its own reads":
                    if row["species"] in seen:
                        continue
                    seen.add(row["species"])
                    name = "its own reads (Flye)"
                else:
                    name = f"{label}, its bin"
                print(
                    f"| {run.name} | {row['species']} | {d.get(row['species'], '')} | {name} | {row['sequences']} | "
                    f"{row['genome_fraction']} | {kb(row['nga50'])} | {row['misassemblies_10kb']} | "
                    f"{row['errors_per_100kb']} |"
                )

    print("\n## The reads, split by their contig's bin\n")
    print("| Run | Assembler | Species | Reads | Given its species (%) | Given another (%) | On unbinned contigs (%) | Unmapped (%) | Precision (%) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        for key, label in ASSEMBLERS.items():
            # metaTOR's bins, then the same with the unbinned contigs attached by their Hi-C pairs.
            for folder, name in ((key, label), (f"{key}_attached", f"{label}, unbinned contigs attached")):
                for row in read_tsv(run / "eval" / folder / "split.tsv"):
                    print(
                        f"| {run.name} | {name} | {row['species']} | {int(row['reads']):,} | "
                        f"{row['given_its_species']} | {row['given_another']} | {row['on_unbinned_contigs']} | "
                        f"{row['unmapped']} | {row['precision']} |"
                    )

    print("\n## The contigs metaTOR left unbinned, attached to a bin by their Hi-C pairs\n")
    print("| Run | Assembler | Contig | Length (kb) | Its species | Pairs within it | Pairs with bins | "
          "Top bin's species | Enrichment, top / next bin | Attached |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        for key, label in ASSEMBLERS.items():
            truth = {row["contig"]: row["species"] for row in read_tsv(run / "eval" / key / "contigs.tsv")}
            bin_species = {row["bin"]: row["species"] for row in read_tsv(run / "eval" / key / "bins.tsv")}
            for row in read_tsv(run / f"contacts_{key}" / "contacts.tsv"):
                print(
                    f"| {run.name} | {label} | {row['contig'].split('_len-')[0]} | {int(row['length']) / 1000:,.1f} | "
                    f"{truth.get(row['contig'], '?')} | {int(row['pairs_within']):,} | "
                    f"{int(row['pairs_with_bins']):,} | {bin_species.get(row['top_bin'], 'none')} | "
                    f"{row['top_enrichment']} / {row['next_enrichment']} | {row['attached']} |"
                )

    print("\n## Each species scaffolded by YaHS: its bin of the pooled assembly, against its own assembly\n")
    print("| Run | Species | Contigs scaffolded | Sequences | Genome fraction (%) | NGA50 (kb) | Misassemblies | "
          "Errors per 100 kb | Nuclear chromosomes whole in one sequence | Of them sharing a sequence |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        for key in [*ASSEMBLERS, "own"]:
            label = "its own reads (Flye)" if key == "own" else f"{ASSEMBLERS[key]}, its bin"
            for row in read_tsv(run / f"scaffold_{key}" / "scaffolds.tsv"):
                print(
                    f"| {run.name} | {row['group']} | {label} | {row['sequences']} | {row['genome_fraction']} | "
                    f"{kb(row['nga50'])} | {row['misassemblies_10kb']} | {row['errors_per_100kb']} | "
                    f"{row['whole_in_one_sequence']} of {row['chromosomes']} | {row['sharing_a_sequence']} |"
                )

    print("\n## The mixes\n")
    print("| Run | Species | Reads drawn | Bases drawn | Depth (x) | Chimeras of two species, the most of it this one's |")
    print("|---|---|---|---|---|---|")
    for run in runs:
        for row in read_tsv(run / "mix" / "mix.tsv"):
            print(
                f"| {run.name} | {row['species']} | {int(row['reads_drawn']):,} | {int(row['bases_drawn']):,} | "
                f"{row['depth_drawn']} | {row.get('chimeras', '0')} |"
            )
        for row in read_tsv(run / "hic_mixed" / "mix_hic.tsv"):
            print(f"| {run.name} | {row['species']}, Hi-C | {int(row['pairs']):,} pairs | | | "
                  f"{int(row['pairs_between_species']):,} pairs swapped with the other species |")  # fmt: skip

    print("\n## What it cost\n")
    print("| Run | Step | Wall time (min) | Peak memory (GB) |")
    print("|---|---|---|---|")
    for run in runs:
        for name, (seconds, peak, status) in times(run).items():
            flag = "" if status == 0 else f" (exit {status})"
            print(f"| {run.name} | {name}{flag} | {seconds / 60:.1f} | {peak:.1f} |")


if __name__ == "__main__":
    main()
