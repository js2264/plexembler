"""The species without an NCBI genome, on NCBI's taxonomy, with their data beside them.
-> fungi/no_genome_tree.png, fungi/no_genome.tsv

venv/bin/python curation/tree_figure.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

S = Path(__file__).resolve().parent.parent
# fungi/curation/ in the repository, scripts/ beside fungi/ where the list was made.
F = S if S.name == "fungi" else S / "fungi"
W = S / "work"
cat = pd.read_csv(F / "catalog.tsv", sep="\t", keep_default_na=False)
rel = pd.read_csv(W / "groupB_relatives.tsv", sep="\t", keep_default_na=False)
sp_papers = pd.read_pickle(W / "study_papers.pkl")
b = cat[(cat.pool != "") & (cat.no_ncbi_assembly.astype(str) == "True")].copy()
genus_asm = rel.drop_duplicates("genus").set_index("genus").genus_asm.to_dict()

# A species' paper: one reporting its nanopore study, sure or likely.
prim = sp_papers[sp_papers.primary]
likely = set(prim[prim.source.str.contains("likely")].study)
sure = set(prim[~prim.source.str.contains("likely")].study)


def paper(row):
    studies = (
        set(row.ont_studies.split(","))
        | set(row.wgs_studies.split(","))
        | set(row.hic_studies.split(","))
    )
    studies.discard("")
    if studies & sure:
        return "yes"
    if studies & likely:
        return "likely"
    return "no"


b["paper"] = b.apply(paper, axis=1)
# Read by hand: a submitter's BioProject record that names the species' or genus' description, or
# the lab's other work, is no genome paper; a mitochondrial genome is not the nuclear one.
RELATED = {"VictSpMUT5898", "VictSpMUT5937", "CephSpMUT6686", "Hygui"}
b.loc[b.id.isin(RELATED), "paper"] = "related"
b.loc[b.id == "Tcap", "paper"] = "mito"
b["depth"] = pd.to_numeric(b.ont_depth, errors="coerce")
b["unnamed"] = b.species.str.contains(r" sp\.")
b["leaf"] = np.where(b.unnamed, b.genus + " sp.", b.species)
b.to_csv(
    F / "no_genome.tsv",
    sep="\t",
    index=False,
    columns=[
        "id",
        "species",
        "group",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "strain",
        "biosample",
        "genome_size",
        "size_source",
        "chemistry",
        "ont_bases",
        "ont_depth",
        "hic",
        "wgs",
        "rna",
        "ont_studies",
        "papers",
        "paper",
        "pool",
        "flags",
    ],
)

leaves = []
for (ph, cl, od, leaf), g in b.groupby(
    ["phylum", "class", "order", "leaf"], sort=False
):
    chem = sorted(set(g.chemistry))
    d = g.depth.dropna()
    n = len(g)
    leaves.append(
        {
            "phylum": ph,
            "class": cl,
            "order": od,
            "leaf": leaf,
            "n": n,
            "genus": g.genus.iloc[0],
            "hic": (g.hic != "").sum(),
            "rna": (g.rna != "").sum(),
            "chem": chem[0].upper()
            if len(chem) == 1 and chem[0] != "NA"
            else ("?" if chem == ["NA"] else "mixed"),
            "depth": (
                f"{d.min():.0f}\u2013{d.max():.0f}x" if n > 1 else f"{d.iloc[0]:.0f}x"
            )
            if len(d)
            else f"{g.ont_bases.astype(float).sum() / 1e9:.1f} Gb †",
            "asm": genus_asm.get(g.genus.iloc[0], 0),
            "paper": (g.paper == "yes").sum(),
            "paper_likely": (g.paper == "likely").sum(),
            "paper_related": (g.paper == "related").sum(),
            "paper_mito": (g.paper == "mito").sum(),
            "gb": g.ont_bases.astype(float).sum() / 1e9
            if "ont_bases" in g
            else float("nan"),
        }
    )
L = pd.DataFrame(leaves)
PHYLA = ["Ascomycota", "Basidiomycota", "Mortierellomycota"]
L["p_order"] = L.phylum.map({p: i for i, p in enumerate(PHYLA)})
L = L.sort_values(["p_order", "class", "order", "leaf"]).reset_index(drop=True)

# Colors: the reference palette's first three categorical slots (validated all-pairs).
COLOR = {
    "Ascomycota": "#257de0",
    "Basidiomycota": "#f47230",
    "Mortierellomycota": "#00b894",
}
INK, INK2, RULE = "#191919", "#666666", "#d9d9d9"

n = len(L)
row_h = 0.34
fig_h = 1.6 + n * row_h
fig, ax = plt.subplots(figsize=(13.5, fig_h), dpi=200)
fig.patch.set_facecolor("#ffffff")
ax.set_facecolor("#ffffff")
ax.set_xlim(-0.2, 14.1)
ax.set_ylim(n + 0.2, -3.3)
ax.axis("off")

X = {"root": 1.45, "phylum": 1.8, "class": 2.3, "order": 2.85, "leaf": 3.25}
SHIFT = 0.7  # the table, right of the longer tree
y = {i: i for i in range(n)}


def span(rows):
    return min(rows), max(rows)


lw = 1.6
# leaves to orders
for (ph, _cl, _od), g in L.groupby(["phylum", "class", "order"], sort=False):
    rows = list(g.index)
    c = COLOR[ph]
    for r in rows:
        ax.plot([X["order"], X["leaf"]], [r, r], color=c, lw=lw, solid_capstyle="round")
    lo, hi = span(rows)
    ax.plot([X["order"], X["order"]], [lo, hi], color=c, lw=lw)
    L.loc[rows, "order_y"] = (lo + hi) / 2
# orders to classes
for (ph, cl), g in L.groupby(["phylum", "class"], sort=False):
    c = COLOR[ph]
    ys = sorted(set(g.order_y))
    for yy in ys:
        ax.plot([X["class"], X["order"]], [yy, yy], color=c, lw=lw)
    lo, hi = min(ys), max(ys)
    ax.plot([X["class"], X["class"]], [lo, hi], color=c, lw=lw)
    cy = (lo + hi) / 2
    L.loc[g.index, "class_y"] = cy
    ax.text(
        X["class"] + 0.05,
        min(g.index) - 0.2,
        cl,
        fontsize=7.0,
        color=INK2,
        ha="left",
        va="bottom",
    )
# classes to phyla
for ph, g in L.groupby("phylum", sort=False):
    c = COLOR[ph]
    ys = sorted(set(g.class_y))
    for yy in ys:
        ax.plot([X["phylum"], X["class"]], [yy, yy], color=c, lw=lw)
    lo, hi = min(ys), max(ys)
    ax.plot([X["phylum"], X["phylum"]], [lo, hi], color=c, lw=lw)
    py = (lo + hi) / 2
    L.loc[g.index, "phylum_y"] = py
    ax.text(
        X["root"] - 0.12,
        py,
        ph,
        fontsize=8.5,
        color=INK,
        ha="right",
        va="center",
        fontweight="bold",
    )
# phyla to the root
pys = sorted(set(L.phylum_y))
for ph, g in L.groupby("phylum", sort=False):
    ax.plot([X["root"], X["phylum"]], [g.phylum_y.iloc[0]] * 2, color=COLOR[ph], lw=lw)
ax.plot([X["root"], X["root"]], [min(pys), max(pys)], color=INK2, lw=lw)
ax.text(
    X["root"],
    min(pys) - 0.35,
    "Fungi",
    fontsize=8,
    color=INK2,
    ha="center",
    va="bottom",
)

# leaf labels and the data columns
COLS = [
    ("Isolates", 7.25, "center"),
    ("Hi-C", 8.0, "center"),
    ("RNA-seq", 8.8, "center"),
    ("Chemistry", 9.65, "center"),
    ("Nanopore depth", 10.75, "center"),
    ("Genus assemblies\nin NCBI", 12.05, "center"),
    ("Paper", 13.35, "center"),
]
for title, x, ha in COLS:
    ax.text(
        x, -0.9, title, fontsize=8, color=INK, ha=ha, va="bottom", fontweight="bold"
    )
ax.plot([3.2, 14.05], [-0.65, -0.65], color=RULE, lw=0.8)
ax.text(
    X["leaf"] + 0.08,
    -0.9,
    "Species (unnamed isolates of a genus together)",
    fontsize=8,
    color=INK,
    ha="left",
    va="bottom",
    fontweight="bold",
)


def dots(k, n):
    if n == 1:
        return "●" if k else "○"
    return "○" if k == 0 else ("●" if k == n else f"{k} of {n}")


for i, r in L.iterrows():
    if i % 2 == 0:
        ax.add_patch(
            plt.Rectangle((6.75, i - 0.5), 7.3, 1.0, color="#f6f6f6", zorder=0, lw=0)
        )
    name = r.leaf
    ax.text(
        X["leaf"] + 0.08,
        i,
        name,
        fontsize=8.2,
        color=INK,
        ha="left",
        va="center",
        style="italic",
    )
    ax.text(7.25, i, str(r.n), fontsize=8.2, color=INK, ha="center", va="center")
    ax.text(8.0, i, dots(r.hic, r.n), fontsize=8.6, color=INK, ha="center", va="center")
    ax.text(8.8, i, dots(r.rna, r.n), fontsize=8.6, color=INK, ha="center", va="center")
    ax.text(9.65, i, r.chem, fontsize=8.2, color=INK, ha="center", va="center")
    ax.text(10.75, i, r.depth, fontsize=8.2, color=INK, ha="center", va="center")
    asm = int(r.asm)
    ax.text(
        12.05,
        i,
        "0: the first" if asm == 0 else str(asm),
        fontsize=8.2,
        color=INK,
        ha="center",
        va="center",
        fontweight="bold" if asm <= 2 else "normal",
    )
    kinds = [
        (r.paper, "genome"),
        (r.paper_likely, "likely"),
        (r.paper_related, "related only"),
        (r.paper_mito, "mitogenome"),
    ]
    kinds = [(k, w) for k, w in kinds if k]
    if not kinds:
        ptxt = "\u2013"
    elif r.n == 1:
        ptxt = kinds[0][1]
    else:
        ptxt = ", ".join(f"{k} {w}" for k, w in kinds)
    ax.text(13.35, i, ptxt, fontsize=8.2, color=INK, ha="center", va="center")

ax.text(
    -0.15,
    -3.05,
    f"{len(b)} species with nanopore and WGS or Hi-C reads in ENA, and no genome in NCBI "
    "(30 November 2026)",
    fontsize=10.5,
    color=INK,
    ha="left",
    va="center",
    fontweight="bold",
)
ax.text(
    -0.15,
    -2.75,
    "Branches: NCBI's taxonomy (phylum, class, order), not a phylogeny. ● every isolate, ○ none. "
    "Chemistry: R10.4.1, R9, ? left to the pipeline. Bold: genera of 2 NCBI assemblies or fewer. Paper: one reporting\n"
    "the isolate's genome ('likely': not confirmed); 'related only': the species' or genus' description, or other work of the lab.\n"
    "† Bases of nanopore reads: the genome size is unknown, its genus never assembled.",
    fontsize=7.6,
    color=INK2,
    ha="left",
    va="top",
)
handles = [plt.Line2D([0], [0], color=COLOR[p], lw=2.4, label=p) for p in PHYLA]
leg = ax.legend(
    handles=handles,
    loc="lower left",
    bbox_to_anchor=(0.0, -0.01),
    frameon=False,
    fontsize=8,
    ncol=3,
    handlelength=2.2,
)
for t in leg.get_texts():
    t.set_color(INK)
fig.tight_layout(pad=0.6)
out = F / "no_genome_tree.png"
fig.savefig(out, dpi=200, facecolor="#ffffff")
print(out, len(L), "leaves")
