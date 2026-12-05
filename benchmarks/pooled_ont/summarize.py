"""The report's tables, from every run of a runs folder (run_mix.sh's):
binning, assembly quality against each species' own reads, the reads' split,
and what each step cost.

    python3 -I summarize.py <runs folder> [run ...] [--compact] > tables.md

``--compact`` prints the two short tables the report shows instead: each species' bin
against its own reads, and metaFlye's split.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ASSEMBLERS = {
    "metaflye": "metaFlye",
    "flye": "Flye (pool)",
    "myloasm": "myloasm",
    "metamdbg": "metaMDBG",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def depths(run: Path) -> dict[str, str]:
    return {
        row["species"]: row["depth_drawn"] for row in read_tsv(run / "mix" / "mix.tsv")
    }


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


def quality_cell(row: dict, own: dict | None) -> str:
    """A bin's nuclear errors per 100 kb, its misassemblies in brackets, and its nuclear genome
    fraction when it holds over half a point less of the genome than the species' own assembly."""
    text = row.get("nuclear_errors_per_100kb", "NA")
    if row["misassemblies_10kb"] not in ("0", "NA", ""):
        text += f" [{row['misassemblies_10kb']}]"
    try:
        fraction = float(row["nuclear_genome_fraction"])
        if own and float(own["nuclear_genome_fraction"]) - fraction > 0.5:
            text += f", {fraction:.1f} %"
    except (KeyError, ValueError):
        pass
    return text


def binning_cell(summary: dict) -> str:
    """One meta-assembly's bins, in short: how many, and what is wrong with them, if anything."""
    issues = []
    for row in summary["species"]:
        bins = int(row["bins"])
        if bins == 0:
            issues.append(f"{row['species']} in no bin")
        elif bins > 1:
            issues.append(f"{row['species']} in {bins} bins")
        if row["contamination"] not in ("NA", "") and float(row["contamination"]) > 0:
            issues.append(
                f"{row['species']}'s bins {float(row['contamination']):.2f} % another's contigs"
            )
    for row in summary["bins_detail"]:
        foreign = int(row.get("foreign_bp", 0) or 0)
        if foreign:
            issues.append(
                f"{row['species']}'s bin holds {foreign / 1000:.1f} kb of another species"
            )
    text = f"{summary['bins']} bin" + ("s" if summary["bins"] != 1 else "")
    return text + (": " + "; ".join(issues) if issues else ", one per species, pure")


def compact(runs: list[Path]) -> None:
    """The report's short tables: the bins, each species' bin against its own reads, and metaFlye's split."""
    print("## The bins of each meta-assembly\n")
    print("| Run | " + " | ".join(ASSEMBLERS.values()) + " |")
    print("|---|" + "---|" * len(ASSEMBLERS))
    for run in runs:
        cells = []
        for key in ASSEMBLERS:
            path = run / "eval" / key / "summary.json"
            cells.append(
                binning_cell(json.loads(path.read_text())) if path.exists() else ""
            )
        print(f"| {run.name} | " + " | ".join(cells) + " |")
    print()
    print(
        "## Nuclear errors per 100 kb of each species' bin, against its own reads assembled apart\n"
    )
    print(
        "Misassemblies in brackets; the nuclear genome fraction when under the own assembly's.\n"
    )
    print(
        "| Run | Species | Depth (x) | Its own reads (Flye) | "
        + " | ".join(ASSEMBLERS.values())
        + " |"
    )
    print("|---|---|---|---|" + "---|" * len(ASSEMBLERS))
    for run in runs:
        d = depths(run)
        own: dict[str, dict] = {}
        bins: dict[tuple[str, str], dict] = {}
        for key in ASSEMBLERS:
            for row in read_tsv(run / "eval" / key / "quast.tsv"):
                if row["assembly"] == "its own reads":
                    own.setdefault(row["species"], row)
                elif row["assembly"] == "pooled: its bin":
                    bins[(row["species"], key)] = row
        for species in d:
            if species not in own and not any(s == species for s, _ in bins):
                continue
            mine = own.get(species)
            cells = [
                quality_cell(bins[(species, k)], mine)
                if (species, k) in bins
                else ("no bin" if (run / "eval" / k / "quast.tsv").exists() else "")
                for k in ASSEMBLERS
            ]
            print(
                f"| {run.name} | {species} | {d[species]} | {quality_cell(mine, None) if mine else ''} | "
                + " | ".join(cells)
                + " |"
            )
    print(
        "\n## metaFlye's split: each species' reads, by the bin of the contig they align to\n"
    )
    print("| Run | Species | Reads | Given its species (%) | Given another (%) | On unbinned contigs (%) | "
          "Unmapped (%) | Precision (%) | With the unbinned contigs attached: given its species (%) |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        attached = {
            row["species"]: row
            for row in read_tsv(run / "eval" / "metaflye_attached" / "split.tsv")
        }
        for row in read_tsv(run / "eval" / "metaflye" / "split.tsv"):
            more = attached.get(row["species"], {}).get("given_its_species", "")
            print(
                f"| {run.name} | {row['species']} | {int(row['reads']):,} | {row['given_its_species']} | "
                f"{row['given_another']} | {row['on_unbinned_contigs']} | {row['unmapped']} | {row['precision']} | "
                f"{more} |"
            )
    print()


def main() -> None:
    root = Path(sys.argv[1])
    names = [n for n in sys.argv[2:] if n != "--compact"] or sorted(
        p.name for p in root.iterdir() if (p / "eval").is_dir()
    )
    runs = [root / n for n in names]
    if "--compact" in sys.argv[2:]:
        compact(runs)
        return

    print("## Binning\n")
    print("| Run | Depths (x) | Assembler | Contigs | Bins | Species: completeness / contamination (%) | "
          "Bases from another species in a bin | Unbinned contigs |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|")
    for run in runs:
        d = depths(run)
        for key, label in ASSEMBLERS.items():
            path = run / "eval" / key / "summary.json"
            if not path.exists():
                continue
            s = json.loads(path.read_text())
            per = "; ".join(
                f"{r['species']} {float(r['completeness']):.1f} / {float(r['contamination']):.2f}"
                + (f" ({r['bins']} bins)" if int(r["bins"]) > 1 else "")
                if r["completeness"] != "NA" and r["contamination"] != "NA"
                else f"{r['species']} no bin"
                for r in s["species"]
            )
            loose = "; ".join(
                f"{r['species']} {unbinned(r)}" for r in s["species"] if r["unbinned"]
            )
            chimeric = (
                f" chimeric: {', '.join(s['chimeric_contigs'])}"
                if s["chimeric_contigs"]
                else ""
            )
            depth_text = ", ".join(f"{k} {v}" for k, v in d.items())
            # Bases of a bin's contigs aligned to another species' reference (evaluate's foreign_bp).
            foreign = "; ".join(
                f"{b['species']} {int(b['foreign_bp']) / 1000:.1f} kb"
                for b in s["bins_detail"]
                if int(b.get("foreign_bp", 0) or 0) > 0
            )
            if not any("foreign_bp" in b for b in s["bins_detail"]):
                foreign = "not measured"
            print(
                f"| {run.name} | {depth_text} | {label} | {s['contigs']} | {s['bins']} | {per} | "
                f"{foreign or 'none'} | {loose or 'none'}{chimeric} |"
            )

    print(
        "\n## Each species' assembly: its bin of the pooled assembly, against its own reads assembled apart\n"
    )
    print("| Run | Species | Depth (x) | Assembly | Sequences | Nuclear genome fraction (%) | NGA50 (kb) | Misassemblies | "
          "Errors per 100 kb, nuclear | Mitochondrion covered (%) |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|---|")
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
                    f"{row.get('nuclear_genome_fraction', 'NA')} | {kb(row['nga50'])} | {row['misassemblies_10kb']} | "
                    f"{row.get('nuclear_errors_per_100kb', 'NA')} | {row.get('organelles_covered', 'NA')} |"
                )

    print("\n## The reads, split by their contig's bin\n")
    print(
        "| Run | Assembler | Species | Reads | Given its species (%) | Given another (%) | On unbinned contigs (%) | Unmapped (%) | Precision (%) |"
    )
    print("|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        for key, label in ASSEMBLERS.items():
            # metaTOR's bins, then the same with the unbinned contigs attached by their Hi-C pairs.
            for folder, name in (
                (key, label),
                (f"{key}_attached", f"{label}, unbinned contigs attached"),
            ):
                for row in read_tsv(run / "eval" / folder / "split.tsv"):
                    print(
                        f"| {run.name} | {name} | {row['species']} | {int(row['reads']):,} | "
                        f"{row['given_its_species']} | {row['given_another']} | {row['on_unbinned_contigs']} | "
                        f"{row['unmapped']} | {row['precision']} |"
                    )

    print(
        "\n## The contigs metaTOR left unbinned, attached to a bin by their Hi-C pairs\n"
    )
    print("| Run | Assembler | Contig | Length (kb) | Its species | Pairs within it | Pairs with bins | "
          "Top bin's species | Enrichment, top / next bin | Attached |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        for key, label in ASSEMBLERS.items():
            truth = {
                row["contig"]: row["species"]
                for row in read_tsv(run / "eval" / key / "contigs.tsv")
            }
            bin_species = {
                row["bin"]: row["species"]
                for row in read_tsv(run / "eval" / key / "bins.tsv")
            }
            for row in read_tsv(run / f"contacts_{key}" / "contacts.tsv"):
                print(
                    f"| {run.name} | {label} | {row['contig'].split('_len-')[0]} | {int(row['length']) / 1000:,.1f} | "
                    f"{truth.get(row['contig'], '?')} | {int(row['pairs_within']):,} | "
                    f"{int(row['pairs_with_bins']):,} | {bin_species.get(row['top_bin'], 'none')} | "
                    f"{row['top_enrichment']} / {row['next_enrichment']} | {row['attached']} |"
                )

    print(
        "\n## Each species scaffolded by YaHS: its bin of the pooled assembly, against its own assembly\n"
    )
    print("| Run | Species | Scaffolded from | Sequences | Nuclear genome fraction (%) | NGA50 (kb) | Misassemblies | "
          "Errors per 100 kb, nuclear | Nuclear chromosomes whole in one sequence | Of them sharing a sequence |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|---|")
    for run in runs:
        for key in [*ASSEMBLERS, "own"]:
            label = (
                "its own reads (Flye)"
                if key == "own"
                else f"{ASSEMBLERS[key]}, its bin"
            )
            for row in read_tsv(run / f"scaffold_{key}" / "scaffolds.tsv"):
                print(
                    f"| {run.name} | {row['group']} | {label} | {row['sequences']} | "
                    f"{row.get('nuclear_genome_fraction', 'NA')} | {kb(row['nga50'])} | {row['misassemblies_10kb']} | "
                    f"{row.get('nuclear_errors_per_100kb', 'NA')} | "
                    f"{row['whole_in_one_sequence']} of {row['chromosomes']} | {row['sharing_a_sequence']} |"
                )

    print("\n## The mixes\n")
    print(
        "| Run | Species | Reads drawn | Bases drawn | Depth (x) | Chimeras of two species, the most of it this one's |"
    )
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
