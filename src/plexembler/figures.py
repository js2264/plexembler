"""The report's plots, as Plotly figures: their data and layout, which the
report kit's page draws with plotly.js (``write_html``'s ``figures``).

A figure names no colour where the page's palette should choose one: the kit
gives each trace its colour, light or dark. Each builder takes plain rows, as
the pipeline's tables give them, and returns ``None`` when it has nothing to
draw.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

#: Two rRNA genes of one locus are this close, at most (an rDNA unit is 9 kb
#: in a yeast; an array, its units one after the other).
RDNA_GAP = 20_000
#: A legend above its plot, in the traces' order: below, it meets the x
#: axis's title.
LEGEND = {
    "orientation": "h",
    "x": 0,
    "y": 1.02,
    "yanchor": "bottom",
    "traceorder": "normal",
}
#: The rRNA genes of the 35S precursor, which make an rDNA locus; the 5S
#: genes, dispersed in some yeasts (S. pombe's), are left out.
RDNA_GENES = ("18S_rRNA", "5_8S_rRNA", "28S_rRNA")


@dataclass(frozen=True)
class Locus:
    """An rDNA locus: its sequence, its span and its genes, by kind."""

    sequence: str
    start: int
    end: int
    genes: dict[str, int]

    @property
    def label(self) -> str:
        kinds = ", ".join(
            f"{name.removesuffix('_rRNA').replace('_', '.')} \N{MULTIPLICATION SIGN}{count}"
            for name, count in sorted(self.genes.items())
        )
        return f"rDNA: {kinds}"


def read_rrna(lines: Sequence[str]) -> list[Locus]:
    """barrnap's GFF: the 18S, 5.8S and 28S genes, those of one sequence
    within ``RDNA_GAP`` of each other one locus."""
    genes: dict[str, list[tuple[int, int, str]]] = {}
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        cells = line.rstrip("\n").split("\t")
        if len(cells) < 9:
            continue
        attributes = dict(
            item.split("=", 1) for item in cells[8].split(";") if "=" in item
        )
        name = attributes.get("Name", "")
        if name in RDNA_GENES:
            genes.setdefault(cells[0], []).append((int(cells[3]), int(cells[4]), name))
    loci = []
    for sequence, found in genes.items():
        found.sort()
        start, end, kinds = found[0][0], found[0][1], {found[0][2]: 1}
        for gene_start, gene_end, name in found[1:]:
            if gene_start - end <= RDNA_GAP:
                end = max(end, gene_end)
                kinds[name] = kinds.get(name, 0) + 1
                continue
            loci.append(Locus(sequence, start, end, kinds))
            start, end, kinds = gene_start, gene_end, {name: 1}
        loci.append(Locus(sequence, start, end, kinds))
    return loci


def karyotype(
    sequences: Sequence[tuple[str, int, str]],
    telomeres: dict[str, tuple[int, int]] | None = None,
    centromeres: dict[str, list[int]] | None = None,
    loci: Sequence[Locus] = (),
) -> dict | None:
    """The genome's chromosomes and organelles to scale, each a bar: its
    telomeres at its ends, its centromere (a dicentric one's two), its rDNA
    loci. ``sequences``: (name, length, role), in the genome's order."""
    shown = [s for s in sequences if s[2] in ("chromosome", "organelle")]
    if not shown:
        return None
    telomeres = telomeres or {}
    centromeres = centromeres or {}
    names = [name for name, _length, _role in shown]
    lengths = {name: length for name, length, _role in shown}
    data: list[dict] = [
        {
            "type": "bar",
            "orientation": "h",
            "name": "Sequence",
            "y": names,
            "x": [lengths[n] for n in names],
            "customdata": [role for _name, _length, role in shown],
            "hovertemplate": "%{y}, %{customdata}: %{x:,} bp<extra></extra>",
            "opacity": 0.35,
        }
    ]
    ends_x, ends_y, ends_text = [], [], []
    for name in names:
        left, right = telomeres.get(name, (0, 0))
        if left:
            ends_x.append(0)
            ends_y.append(name)
            ends_text.append(f"{name}: a telomere at its start, {left:,} bp")
        if right:
            ends_x.append(lengths[name])
            ends_y.append(name)
            ends_text.append(f"{name}: a telomere at its end, {right:,} bp")
    if ends_x:
        data.append(
            {
                "type": "scatter",
                "mode": "markers",
                "name": "Telomere",
                "x": ends_x,
                "y": ends_y,
                "text": ends_text,
                "hovertemplate": "%{text}<extra></extra>",
                "marker": {"symbol": "line-ns-open", "size": 16, "line": {"width": 4}},
            }
        )
    marks_x, marks_y, marks_text = [], [], []
    for name in names:
        for index, position in enumerate(centromeres.get(name, [])):
            marks_x.append(position)
            marks_y.append(name)
            kind = "its centromere" if index == 0 else "a second centromere"
            marks_text.append(f"{name}: {kind}, at {position:,}")
    if marks_x:
        data.append(
            {
                "type": "scatter",
                "mode": "markers",
                "name": "Centromere",
                "x": marks_x,
                "y": marks_y,
                "text": marks_text,
                "hovertemplate": "%{text}<extra></extra>",
                "marker": {"symbol": "diamond", "size": 11},
            }
        )
    placed = [locus for locus in loci if locus.sequence in lengths]
    if placed:
        data.append(
            {
                "type": "scatter",
                "mode": "markers",
                "name": "rDNA",
                "x": [(locus.start + locus.end) // 2 for locus in placed],
                "y": [locus.sequence for locus in placed],
                "text": [
                    f"{locus.sequence}: {locus.label}, {locus.start:,}-{locus.end:,}"
                    for locus in placed
                ],
                "hovertemplate": "%{text}<extra></extra>",
                "marker": {"symbol": "star", "size": 12},
            }
        )
    return {
        "data": data,
        "layout": {
            "barmode": "overlay",
            "height": 120 + 26 * len(names),
            "xaxis": {"title": {"text": "Position (bp)"}, "rangemode": "tozero"},
            "yaxis": {"autorange": "reversed", "type": "category"},
            "legend": LEGEND,
            "margin": {"l": 120, "r": 20, "t": 40, "b": 50},
        },
    }


def bars(
    labels: Sequence[str],
    values: Sequence[float | None],
    axis: str,
    text: Sequence[str] | None = None,
    name: str = "",
) -> dict | None:
    """One bar per label; ``text``, each bar's hover."""
    if not labels:
        return None
    trace: dict = {
        "type": "bar",
        "x": list(labels),
        "y": list(values),
        "name": name,
        "hovertemplate": "%{x}: %{y}<extra></extra>",
    }
    if text is not None:
        trace["text"] = list(text)
        trace["hovertemplate"] = "%{x}: %{text}<extra></extra>"
        trace["textposition"] = "none"
    return {
        "data": [trace],
        "layout": {
            "height": 320,
            "yaxis": {"title": {"text": axis}, "rangemode": "tozero"},
            "margin": {"l": 60, "r": 20, "t": 10, "b": 80},
        },
    }


def copies(
    chromosomes: Sequence[str],
    by_source: Mapping[str, Sequence[float | None]],
    ploidy: int,
) -> dict | None:
    """Each chromosome's copies, a bar by library, and the ploidy, a line."""
    if not chromosomes or not by_source:
        return None
    return {
        "data": [
            {
                "type": "bar",
                "name": source,
                "x": list(chromosomes),
                "y": list(values),
                "hovertemplate": "%{x}: %{y:.2f} copies ("
                + source
                + ")<extra></extra>",
            }
            for source, values in by_source.items()
        ],
        "layout": {
            "barmode": "group",
            "height": 340,
            "yaxis": {"title": {"text": "Copies"}, "rangemode": "tozero"},
            "shapes": [
                {
                    "type": "line",
                    "xref": "paper",
                    "x0": 0,
                    "x1": 1,
                    "y0": ploidy,
                    "y1": ploidy,
                    "line": {"dash": "dash", "width": 1.5},
                }
            ],
            "legend": LEGEND,
            "margin": {"l": 60, "r": 20, "t": 40, "b": 60},
        },
    }


def allele_balance(
    bins: Sequence[float], by_source: Mapping[str, Sequence[int]]
) -> dict | None:
    """The heterozygous sites by their second allele's share of their reads,
    a bar by caller at its bin's middle (``bins`` are their lower bounds): a
    diploid's peak at 0.5, a triploid's at 0.33."""
    if not bins or not by_source or not any(sum(v) for v in by_source.values()):
        return None
    width = bins[1] - bins[0] if len(bins) > 1 else 0.0
    ranges = [f"{low:.2f}-{low + width:.2f}" for low in bins]
    return {
        "data": [
            {
                "type": "bar",
                "name": source,
                "x": [round(low + width / 2, 4) for low in bins],
                "y": list(counts),
                "customdata": ranges,
                "hovertemplate": "%{customdata}: %{y:,} sites ("
                + source
                + ")<extra></extra>",
            }
            for source, counts in by_source.items()
        ],
        "layout": {
            "barmode": "group",
            "height": 320,
            "xaxis": {"title": {"text": "The second allele's share of the reads"}},
            "yaxis": {"title": {"text": "Heterozygous sites"}, "rangemode": "tozero"},
            "legend": LEGEND,
            "margin": {"l": 60, "r": 20, "t": 40, "b": 60},
        },
    }


def composition(
    libraries: Sequence[str], parts: Mapping[str, Sequence[float]]
) -> dict | None:
    """Each library's pairs, stacked by what became of them (a share by
    species, ambiguous, between species, ...), in percent of its pairs."""
    if not libraries or not parts:
        return None
    return {
        "data": [
            {
                "type": "bar",
                "orientation": "h",
                "name": part,
                "y": list(libraries),
                "x": list(values),
                "hovertemplate": "%{y}: %{x:.1f} % " + part + "<extra></extra>",
            }
            for part, values in parts.items()
        ],
        "layout": {
            "barmode": "stack",
            "height": 120 + 40 * len(libraries),
            "xaxis": {"title": {"text": "Pairs (%)"}, "range": [0, 100]},
            "yaxis": {"autorange": "reversed", "type": "category"},
            "legend": LEGEND,
            "margin": {"l": 120, "r": 20, "t": 40, "b": 50},
        },
    }


def heatmap(
    labels: Sequence[str], matrix: Sequence[Sequence[float | None]], scale: str
) -> dict | None:
    """A square matrix between the pool's species, its cells' values shown."""
    if not labels:
        return None
    return {
        "data": [
            {
                "type": "heatmap",
                "x": list(labels),
                "y": list(labels),
                "z": [list(row) for row in matrix],
                "colorbar": {"title": {"text": scale}},
                "hovertemplate": "%{y} \N{MULTIPLICATION SIGN} %{x}: %{z:.2f} "
                + scale
                + "<extra></extra>",
            }
        ],
        "layout": {
            "height": 160 + 40 * len(labels),
            "yaxis": {"autorange": "reversed"},
            "margin": {"l": 100, "r": 20, "t": 10, "b": 80},
        },
    }
