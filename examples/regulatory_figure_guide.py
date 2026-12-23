"""Recreate the synthetic guide to same-variant support with scrfu[plotting].

Run from a checkout with regulatory_counting_units.py and regulatory_local_files.py
beside this file. The only changed input in the second example is one invented
peak's ordered variant key. No files are downloaded and no effects are fitted.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import scrfu

if __package__:
    from .regulatory_counting_units import synthetic_inputs
    from .regulatory_local_files import export_table
else:
    from regulatory_counting_units import synthetic_inputs
    from regulatory_local_files import export_table

INK = "#152C42"
MUTED = "#4D6376"
COLORS = {"rfu": "#7254A5", "variant": INK, "gene": "#0077A7", "peak": "#C55516"}
GUIDES = ["1:100:A:G", "1:200:C:T"]


def prepare_example(*, move_peak=False):
    """Change one key in a fresh copy of the fixture and repeat the same matching."""
    inputs = synthetic_inputs()
    if move_peak:
        peaks = inputs["caqtl"]
        peaks.loc[peaks.peak.eq("peak_X"), "variant_id"] = GUIDES[0]
    result = scrfu.tl.regulatory_triangulation(**inputs, allow_allele_reversal=False)
    summary = scrfu.tl.regulatory_overlap_summary(result)
    display = scrfu.tl.prepare_regulatory_overlap_plot(summary, level="all")
    locus = scrfu.tl.prepare_regulatory_locus(
        **inputs,
        genome_build="GRCh38",
        chromosome="1",
        start=50,
        end=250,
        rfu_label="split_R",
        gene="gene_X",
        peak="peak_X",
    )
    return inputs, result, summary, display, locus


def heading(fig, number, title):
    fig.text(
        0.04,
        0.925,
        f"scRFU     /     SYNTHETIC QTL     /     {number:02d}",
        color=MUTED,
        fontsize=9,
        weight="bold",
    )
    fig.text(0.04, 0.835, title, fontsize=17, weight="bold")


def network_figure(graphs):
    """Label each target directly. All entities within a column share one scope."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(8.4, 6.0), height_ratios=[1, 1.48])
    fig.subplots_adjust(left=0.04, right=0.96, top=0.705, bottom=0.115, hspace=0.47)
    heading(fig, 1, "Do both layers match the same variant?")
    for ax, graph, title in zip(
        axes,
        graphs,
        (
            "A    Two variants in one RFU",
            "B    One variant in two RFUs",
        ),
        strict=True,
    ):
        scrfu.pl.regulatory_network(
            graph,
            ax=ax,
            palette=COLORS,
            node_size=110,
            labels=False,
            legend=False,
        )
        ax.set_title("")
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=10)
        ax.set_xlim(-0.8, 2.8)
        ax.set_ylim(-0.09, 1.25)
        for node in graph.display_nodes.itertuples():
            offset, align = {"rfu": ((-11, 0), "right"), "variant": ((0, 12), "center")}.get(
                node.kind, ((11, 0), "left")
            )
            layer = {"gene": "eQTL", "peak": "caQTL"}.get(node.kind)
            ax.annotate(
                f"{node.label}  ·  {layer}" if layer else node.label,
                (node.x, node.y),
                xytext=offset,
                textcoords="offset points",
                ha=align,
                va="center",
                weight="bold",
                color=COLORS[node.kind],
                parse_math=False,
            )
    fig.text(
        0.04,
        0.035,
        "GRCh38     /     RFU reference  demo_ref     /     Source  invented · v1 · example",
        color=MUTED,
        fontsize=9,
    )
    return fig


def comparison_figure(display):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8.4, 5.1))
    fig.subplots_adjust(left=0.30, right=0.98, top=0.705, bottom=0.21)
    heading(fig, 2, "One shared variant, two variant–RFU pairs")
    scrfu.pl.regulatory_overlap(
        display,
        normalize=True,
        ax=ax,
        palette={
            "eqtl_only": COLORS["gene"],
            "caqtl_only": COLORS["peak"],
            "different_variants_only": "#A94780",
            "same_variant_eqtl_caqtl": "#00846A",
            "neither_eqtl_caqtl": "#778C9F",
        },
    )
    ax.set_title("")
    policy = display.provenance["summary"]
    ax.set_xlabel("")
    fig.text(
        0.04,
        0.102,
        "Each bar shows a fraction of its column’s denominator. Only RFUs include unresolved records.",
        color=MUTED,
        fontsize=9,
    )
    fig.text(
        0.04,
        0.048,
        f"{policy['included_exact_pairs']} exact matches    /    {policy['included_reversed_pairs']} reversed    /    "
        f"{policy['unresolved_rfu_records']} unresolved RFU-QTL record    /    GWAS unsupplied",
        color=MUTED,
        fontsize=9,
    )
    return fig


def locus_figure(original, changed):
    """Use the same positions and p-value scale in both columns."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 2, figsize=(8.4, 5.0), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.205, right=0.96, top=0.68, bottom=0.19, hspace=0.24, wspace=0.17)
    heading(fig, 3, "What if only the peak’s variant changes?")
    layers = (
        ("rfu_qtl", "rfu", "split_R"),
        ("eqtl", "gene", "gene_X"),
        ("caqtl", "peak", "peak_X"),
    )
    for col, locus in enumerate((original, changed)):
        for row, (layer, kind, label) in enumerate(layers):
            ax = axes[row, col]
            track = locus.tracks.loc[locus.tracks.layer.eq(layer), "track_id"].item()
            scrfu.pl.regulatory_locus(
                locus,
                track=track,
                ax=ax,
                variant_guides=GUIDES,
                ylim=(0, 4),
                highlight_shared=False,
                color=COLORS[kind],
                size=85,
                legend=False,
                title="",
                ylabel="",
            )
            drawn = locus.points.loc[
                locus.points.track_id.eq(track) & locus.points.plot_status.eq("plotted")
            ]
            ax.vlines(drawn.position, 0, drawn.plot_value, color=COLORS[kind], lw=2, zorder=0.5)
            ax.set_xticks([100, 200], GUIDES)
            ax.set_yticks([0, 2, 4])
            ax.tick_params(length=0, labelsize=9, pad=5, colors=MUTED)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.spines["bottom"].set_color("#C7D4DD")
            ax.set_xlabel("")
            if not col:
                ax.text(
                    -0.17,
                    0.5,
                    label,
                    ha="right",
                    va="center",
                    transform=ax.transAxes,
                    weight="bold",
                    color=COLORS[kind],
                )
        axes[0, col].set_title(
            ("Original keys", "Changed peak key")[col], pad=10, fontsize=12, weight="bold"
        )
    fig.text(
        0.04,
        0.04,
        "GRCh38 chromosome 1     /     Height shows −log₁₀(p)     /     Dotted lines mark positions",
        fontsize=9,
        color=MUTED,
    )
    return fig


def run(outdir: Path):
    """Export the plotted inputs, counts, nodes, edges and points with the figures."""
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    if outdir.exists() and any(outdir.iterdir()):
        raise FileExistsError("Choose an empty output directory")
    outdir.mkdir(parents=True, exist_ok=True)
    inputs, result, summary, display, locus = prepare_example()
    changed, second_result, after, second_display, second_locus = prepare_example(move_peak=True)
    export_table(result.matched_evidence, outdir / "original_matches.tsv")
    export_table(second_result.matched_evidence, outdir / "changed_matches.tsv")
    graphs = [
        scrfu.tl.prepare_regulatory_network(result, rfu_labels=labels)
        for labels in (["split_R"], ["shared_R", "shared_S"])
    ]
    for layer, table in inputs.items():
        export_table(table, outdir / f"{layer}.tsv")
    export_table(changed["caqtl"], outdir / "changed_caqtl.tsv")
    for name, graph in zip(("split", "shared"), graphs, strict=True):
        export_table(graph.display_nodes, outdir / f"{name}_nodes.tsv")
        export_table(graph.display_edges, outdir / f"{name}_edges.tsv")
    for name, table, counts, region in (
        ("original", summary, display, locus),
        ("changed", after, second_display, second_locus),
    ):
        export_table(table.rfus, outdir / f"{name}_rfus.tsv")
        export_table(counts.counts, outdir / f"{name}_counts.tsv")
        export_table(region.points, outdir / f"{name}_points.tsv")
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "svg.fonttype": "none",
            "svg.hashsalt": "scrfu-guide",
            "pdf.fonttype": 42,
        }
    ):
        for name, draw, args in (
            ("network", network_figure, (graphs,)),
            ("overlap", comparison_figure, (display,)),
            ("locus", locus_figure, (locus, second_locus)),
        ):
            fig = draw(*args)
            try:
                svg = outdir / f"{name}.svg"
                fig.savefig(svg, metadata={"Date": None})
                lines = svg.read_text(encoding="utf-8").splitlines()
                svg.write_text("".join(line.rstrip() + "\n" for line in lines), encoding="utf-8")
                fig.savefig(outdir / f"{name}.pdf", metadata={"CreationDate": None})
                fig.savefig(outdir / f"{name}.png", dpi=300)
            finally:
                plt.close(fig)
    audit = {
        "synthetic": True,
        "scrfu": scrfu.__version__,
        "matplotlib": mpl.__version__,
        "original": display.provenance,
        "changed": second_display.provenance,
        "loci": [locus.provenance, second_locus.provenance],
        "networks": [graph.provenance for graph in graphs],
        "files": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(outdir.iterdir())
        },
    }
    (outdir / "manifest.json").write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    run(parser.parse_args().outdir)
