"""Entirely synthetic local evidence lookup, locus, overlap and association network.

Run this checkout script using an installed scrfu[plotting], from any directory.
No source-path injection, downloads, assignments, fitting or biological inputs.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import sys
from pathlib import Path

import pandas as pd

import scrfu


def synthetic_inputs():
    """25 invented RFU keys; 9 eQTL, 7 caQTL hits, 3 shared, 12 neither.

    Nonmatching molecular variants are shifted by 25 bp, never interpreted as
    LD proxies. Each external file also has one unresolved row and a duplicate.
    All measures are invented, not fitted or calibrated biological results.
    """
    common = {
        "genome_build": "GRCh38",
        "source": "invented_local",
        "release": "synthetic_v1",
        "effect_allele": "G",
        "context": "invented_context",
    }
    rfu = pd.DataFrame(
        [
            dict(
                common,
                variant_id=f"1:{1000 + i * 100}:A:G",
                rfu_label="mock_A" if i < 12 else "mock_B",
                reference_identity="invented_reference",
                pvalue=0 if i == 6 else 10.0 ** -(1 + i % 7),
                beta=(i % 7 - 3) / 5,
            )
            for i in range(25)
        ]
    )
    output = {"rfu_qtl": rfu}
    for layer, target, period, scale in (("eqtl", "gene", 3, 0.1), ("caqtl", "peak", 4, 10.0)):
        table = pd.DataFrame(
            [
                dict(
                    common,
                    variant_id=f"1:{1000 + i * 100 + (0 if i % period == 0 else 25)}:A:G",
                    **{target: f"invented_{target}"},
                    beta=(i % 7 - 3) * scale,
                    pvalue=10.0 ** -(1 + (i * 3) % 8),
                    pip=None if i % 5 == 0 else (i % 9) / 10,
                    independent=i % 2 == 0,
                )
                for i in range(25)
            ]
        )
        unresolved = table.iloc[[0]].assign(variant_id="rs999")
        output[layer] = pd.concat([table, unresolved, table.iloc[[0]]], ignore_index=True)
    return output


def export_table(frame, path):
    # Nested provenance cells use JSON, never delimiter-concatenated identities.
    result = frame.copy(deep=True)
    for column in result:
        if result[column].map(lambda value: isinstance(value, (dict, list, tuple))).any():
            result[column] = result[column].map(
                lambda value: (
                    json.dumps(value, sort_keys=True, allow_nan=False)
                    if isinstance(value, (dict, list, tuple))
                    else value
                )
            )
    result.to_csv(path, sep="\t", index=False)


def create_inputs(outdir: Path):
    """Create invented local files; reject source imports and nonempty outputs."""
    if not Path(scrfu.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()):
        raise RuntimeError("Use a non-editably installed scrfu package, not a source import")
    if outdir.exists() and any(outdir.iterdir()):
        raise FileExistsError("Choose an empty output directory")
    outdir.mkdir(parents=True, exist_ok=True)
    inputs = synthetic_inputs()
    for layer, table in inputs.items():
        export_table(table, outdir / f"input_{layer}.tsv")
    return inputs


def prepare_workflow(outdir: Path, inputs):
    """Reusable installed-API route; the notebook shows these calls explicitly."""
    specs = [
        scrfu.tl.RegulatoryEvidenceSource(
            outdir / f"input_{layer}.tsv",
            layer,
            "tsv",
            "GRCh38",
            "invented_local",
            "ref-alt",
            release="synthetic_v1",
            boolean_columns=("independent",),
            declared_coverage={
                "definition": "invented example rows only; not a tested-variant universe"
            },
        )
        for layer in ("eqtl", "caqtl")
    ]
    lookup = scrfu.tl.lookup_regulatory_evidence(specs, inputs["rfu_qtl"], chunksize=7)
    result = scrfu.tl.regulatory_triangulation(
        inputs["rfu_qtl"], **lookup.as_triangulation_inputs()
    )
    overlap = scrfu.tl.regulatory_overlap_summary(result, conditional_col="independent")
    # Locus context uses the complete SMALL synthetic tables, explicitly distinct
    # from candidate-only lookup. Unmatched positions must remain visible.
    locus = scrfu.tl.prepare_regulatory_locus(
        **inputs,
        genome_build="GRCh38",
        chromosome="1",
        start=900,
        end=3500,
        rfu_label="mock_A",
        zero_pvalue="floor",
        pvalue_floor=1e-10,
    )
    network = scrfu.tl.prepare_regulatory_network(result, max_variants=4)
    return lookup, result, overlap, locus, network


def export_results(outdir: Path, inputs, lookup, result, overlap, locus, network):
    """Validate independent expectations; export the same prepared objects drawn."""
    import matplotlib.pyplot as plt

    # Independent expectations from the modular index rules above.
    coverage = lookup.coverage.set_index("layer")
    assert coverage.rows_scanned.to_dict() == {"caqtl": 27, "eqtl": 27}
    assert coverage.selected_rows.to_dict() == {"caqtl": 8, "eqtl": 10}
    assert coverage.unresolved_rows.eq(1).all()
    assert len(result.matched_evidence) == 16
    assert result.credible_set_overlaps.empty
    counts = overlap.counts.set_index(["level", "metric"])
    assert [
        counts.loc[("variant", key), "n"]
        for key in ("eqtl_only", "caqtl_only", "same_variant_eqtl_caqtl", "neither_eqtl_caqtl")
    ] == [6, 4, 3, 12]
    assert overlap.provenance["denominators"] == {"variant": 25, "variant_rfu": 25, "rfu": 2}
    assert locus.coverage.set_index("layer").selected_records.to_dict() == {
        "rfu_qtl": 12,
        "eqtl": 25,
        "caqtl": 25,
        "gwas": 0,
    }
    assert locus.points.loc[locus.points.layer.eq("rfu_qtl"), "shared_exact"].sum() == 6
    assert network.provenance["input_matched_pairs"] == 16
    assert len(network.edges) == 41
    # First four keys: 1000, 1100, 1200, 1300. Each has an RFU edge;
    # 1000 has both external layers and 1300 has one eQTL: seven edges.
    expected_display = {("rfu_qtl", f"1:{pos}:A:G") for pos in (1000, 1100, 1200, 1300)}
    expected_display |= {("eqtl", "1:1000:A:G"), ("eqtl", "1:1300:A:G"), ("caqtl", "1:1000:A:G")}
    assert len(network.display_edges) == 7
    assert (
        set(zip(network.display_edges.layer, network.display_edges.variant_key, strict=True))
        == expected_display
    )
    for name in ("coverage", "qc", "candidates"):
        export_table(getattr(lookup, name), outdir / f"lookup_{name}.tsv")
    for layer, table in lookup.tables.items():
        export_table(table, outdir / f"selected_{layer}.tsv")
    for name in ("variants", "variant_rfu", "rfus", "counts", "coverage"):
        export_table(getattr(overlap, name), outdir / f"overlap_{name}.tsv")
    export_table(result.matched_evidence, outdir / "matched_pairs.tsv")
    for name in ("points", "tracks", "coverage"):
        export_table(getattr(locus, name), outdir / f"locus_{name}.tsv")
    export_table(network.nodes, outdir / "network_nodes.tsv")
    export_table(network.edges, outdir / "network_edges.tsv")
    export_table(network.display_nodes, outdir / "network_display_nodes.tsv")
    export_table(network.display_edges, outdir / "network_display_edges.tsv")
    plot_tables = {
        level: scrfu.tl.prepare_regulatory_overlap_plot(overlap, level=level)
        for level in ("variant", "variant_rfu", "rfu")
    }
    for level, prepared in plot_tables.items():
        export_table(prepared.counts, outdir / f"overlap_plot_{level}.tsv")
        (outdir / f"overlap_plot_{level}_audit.json").write_text(
            json.dumps(prepared.provenance, indent=2, allow_nan=False) + "\n"
        )
    for name, data in (
        ("lookup", lookup),
        ("overlap", overlap),
        ("locus", locus),
        ("network", network),
    ):
        (outdir / f"{name}_audit.json").write_text(
            json.dumps(data.provenance, indent=2, allow_nan=False) + "\n"
        )
    with plt.rc_context({"font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none"}):
        fig, axes = plt.subplots(
            4,
            1,
            figsize=(7.2, 7.5),
            layout="constrained",
            gridspec_kw={"height_ratios": [1, 1, 1, 0.5]},
        )
        for i, ((_, track), ax) in enumerate(zip(locus.tracks.iterrows(), axes, strict=True)):
            scrfu.pl.regulatory_locus(
                locus,
                track=track.track_id,
                ax=ax,
                size=26,
                legend=i == 0,
                title=f"{'ABCD'[i]}  { {'rfu_qtl': 'RFU-QTL: mock_A', 'eqtl': 'eQTL: invented gene', 'caqtl': 'caQTL: invented peak', 'gwas': 'GWAS: not supplied'}[track.layer] }",
            )
            if i < 3:
                ax.set_xlabel("")
        fig.suptitle("Synthetic locus • supplied measures and exact matches", fontsize=12)
        fig.supxlabel(
            "Invented values; no LD or colocalization. Triangle: raw p=0 at explicit display floor 10⁻¹⁰.\nFull small synthetic source tables provide locus context; selective lookup is audited separately.",
            fontsize=8,
        )
        for suffix in ("pdf", "svg", "png"):
            fig.savefig(outdir / f"regulatory_locus.{suffix}", dpi=300, bbox_inches="tight")
        plt.close(fig)
        fig, ax = plt.subplots(figsize=(9, 4.5), layout="constrained")
        scrfu.pl.regulatory_network(network, ax=ax, fontsize=8)
        ax.set_title("Synthetic network • 4 displayed variants, 7 of 41 association edges")
        fig.supxlabel(
            "Nodes are qualified entities; edges are actual supplied variant-to-target associations.\nNo gene–peak interaction, causal path or sequence similarity is inferred.",
            fontsize=8,
        )
        for suffix in ("pdf", "svg", "png"):
            fig.savefig(outdir / f"regulatory_network.{suffix}", dpi=300, bbox_inches="tight")
        plt.close(fig)
        fig, axes = plt.subplots(3, 1, figsize=(7.2, 9.4), layout="constrained")
        for ax, (_level, prepared) in zip(axes, plot_tables.items(), strict=True):
            scrfu.pl.regulatory_overlap(prepared, ax=ax)
        fig.suptitle("Synthetic regulatory overlap • complete denominators", fontsize=12)
        for suffix in ("pdf", "svg", "png"):
            fig.savefig(outdir / f"regulatory_overlap.{suffix}", dpi=300, bbox_inches="tight")
        plt.close(fig)
    manifest = {
        "synthetic": True,
        "software_version": scrfu.__version__,
        "package_file": scrfu.__file__,
        "dependencies": {
            name: importlib.metadata.version(name) for name in ("pandas", "numpy", "matplotlib")
        },
        "input_origin": "synthetic_inputs() in this script; no biological data",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "installed_source_sha256": {
            name: hashlib.sha256((Path(scrfu.__file__).parent / name).read_bytes()).hexdigest()
            for name in (
                "regulatory.py",
                "regulatory_lookup.py",
                "regulatory_locus.py",
                "regulatory_network.py",
                "regulatory_overlap_plot.py",
                "pl.py",
            )
        },
        "reference_identity": "invented_reference",
        "genome_build": "GRCh38",
        "counting_units": [
            "unique genomic variant",
            "variant-RFU association",
            "normalized evidence record",
            "confirmed matched pair",
        ],
        "lookup_chunksize": 7,
        "significance_filter": None,
        "zero_pvalue_policy": {"policy": "floor", "floor": 1e-10},
        "complete_credible_sets": False,
        "files": {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted(outdir.iterdir())
        },
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    return lookup, overlap, locus, network


def run(outdir: Path):
    """Save prepared tables, editable figures and a hashed synthetic manifest."""
    inputs = create_inputs(outdir)
    prepared = prepare_workflow(outdir, inputs)
    return export_results(outdir, inputs, *prepared)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path)
    run(parser.parse_args().outdir)
