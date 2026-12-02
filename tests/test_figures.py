"""The report's plots, as Plotly figures."""

from plexembler.figures import (
    Locus,
    allele_balance,
    bars,
    composition,
    copies,
    heatmap,
    karyotype,
    read_rrna,
)

#: barrnap's GFF: an rDNA array of two units on chr03, a lone 28S on chr01,
#: and a 5S gene, left out.
GFF = [
    "##gff-version 3",
    "chr03\tbarrnap:0.9\trRNA\t450000\t451800\t0\t-\t.\tName=18S_rRNA;product=18S ribosomal RNA",
    "chr03\tbarrnap:0.9\trRNA\t452000\t452158\t0\t-\t.\tName=5_8S_rRNA;product=5.8S ribosomal RNA",
    "chr03\tbarrnap:0.9\trRNA\t452400\t455800\t0\t-\t.\tName=28S_rRNA;product=28S ribosomal RNA",
    "chr03\tbarrnap:0.9\trRNA\t459100\t460900\t0\t-\t.\tName=18S_rRNA;product=18S ribosomal RNA",
    "chr01\tbarrnap:0.9\trRNA\t100000\t103400\t0\t+\t.\tName=28S_rRNA;product=28S ribosomal RNA",
    "chr01\tbarrnap:0.9\trRNA\t700000\t700120\t0\t+\t.\tName=5S_rRNA;product=5S ribosomal RNA",
    "chr01\tbarrnap:0.9\trRNA\t900000\t903400\t0\t+\t.\tName=28S_rRNA",
    "a broken line",
]


def test_the_rdna_loci():
    loci = read_rrna(GFF)
    assert [(locus.sequence, locus.start, locus.end) for locus in loci] == [
        ("chr03", 450000, 460900),
        ("chr01", 100000, 103400),
        ("chr01", 900000, 903400),
    ]
    assert loci[0].genes == {"18S_rRNA": 2, "5_8S_rRNA": 1, "28S_rRNA": 1}
    assert (
        loci[0].label
        == "rDNA: 18S \N{MULTIPLICATION SIGN}2, 28S \N{MULTIPLICATION SIGN}1, 5.8S \N{MULTIPLICATION SIGN}1"
    )
    assert read_rrna([]) == []


def test_the_karyotype():
    figure = karyotype(
        [
            ("chr01", 1_000_000, "chromosome"),
            ("chr02", 500_000, "chromosome"),
            ("chrM", 80_000, "organelle"),
            ("unplaced_1", 5_000, "unplaced"),
        ],
        {"chr01": (300, 280), "chr02": (0, 310)},
        {"chr01": [150_000], "chr02": [100_000, 400_000]},
        [Locus("chr01", 600_000, 610_000, {"18S_rRNA": 1}), Locus("other", 1, 2, {})],
    )
    assert figure is not None
    bar, ends, centromeres, rdna = figure["data"]
    # The unplaced sequence is left out; the organelle kept.
    assert bar["y"] == ["chr01", "chr02", "chrM"]
    assert bar["x"] == [1_000_000, 500_000, 80_000]
    assert ends["x"] == [0, 1_000_000, 500_000]
    assert ends["y"] == ["chr01", "chr01", "chr02"]
    assert centromeres["x"] == [150_000, 100_000, 400_000]
    assert "a second centromere" in centromeres["text"][2]
    # A locus on a sequence not shown is left out.
    assert rdna["x"] == [605_000] and rdna["y"] == ["chr01"]
    assert figure["layout"]["height"] == 120 + 26 * 3
    # Nothing to mark: the bars alone; nothing to draw: none.
    alone = karyotype([("chr01", 1_000, "chromosome")])
    assert alone is not None and len(alone["data"]) == 1
    assert karyotype([("unplaced_1", 5_000, "unplaced")]) is None


def test_bars_copies_balance_composition_heatmap():
    figure = bars(["wgs", "hic"], [62.0, None], "Share (%)", ["62 %", "NA"])
    assert figure is not None
    assert figure["data"][0]["text"] == ["62 %", "NA"]
    assert bars([], [], "Share (%)") is None
    plain = bars(["a"], [1.0], "Count")
    assert plain is not None and "text" not in plain["data"][0]

    figure = copies(["chr01", "chr02"], {"ont": [2.0, 3.0], "wgs": [2.1, 2.9]}, 2)
    assert figure is not None
    assert [trace["name"] for trace in figure["data"]] == ["ont", "wgs"]
    assert figure["layout"]["shapes"][0]["y0"] == 2
    assert copies([], {"ont": []}, 2) is None

    figure = allele_balance([0.0, 0.02], {"ont": [3, 5]})
    assert figure is not None and figure["data"][0]["y"] == [3, 5]
    # Each bar at its bin's middle, its range in its hover.
    assert figure["data"][0]["x"] == [0.01, 0.03]
    assert figure["data"][0]["customdata"] == ["0.00-0.02", "0.02-0.04"]
    assert allele_balance([0.0], {"ont": [0]}) is None
    alone = allele_balance([0.48], {"wgs": [7]})
    assert alone is not None and alone["data"][0]["x"] == [0.48]

    figure = composition(["wgs"], {"Scer": [60.0], "ambiguous": [40.0]})
    assert figure is not None
    assert figure["layout"]["barmode"] == "stack"
    assert composition([], {}) is None

    figure = heatmap(["a", "b"], [[100.0, 92.5], [92.5, None]], "ANI (%)")
    assert figure is not None and figure["data"][0]["z"][1] == [92.5, None]
    assert heatmap([], [], "ANI (%)") is None
