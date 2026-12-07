"""Additional invented fixture: different regulatory counting units and unknowns.

Run with an installed scrfu[plotting]. Keep regulatory_local_files.py beside this
source example when copying it outside the checkout. No data are downloaded.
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

if __package__:
    from .regulatory_local_files import export_table
else:
    from regulatory_local_files import export_table


def synthetic_inputs():
    """Four resolved keys, five resolved variant–RFU pairs, five RFUs.

    split_R has eQTL/caQTL only at different variants. shared_R and shared_S
    share a doubly supported variant. no_hit_R has a resolved key without supplied
    support. unresolved_R has only an unresolved identifier, not a tested negative.
    """
    common = dict(genome_build="GRCh38", source="invented", release="v1", context="example")
    rfu = pd.DataFrame(
        [
            dict(common, variant_id=v, rfu_label=r, reference_identity="demo_ref", pvalue=p)
            for v, r, p in [
                ("1:100:A:G", "split_R", 0.01),
                ("1:200:C:T", "split_R", 0.001),
                ("1:300:G:A", "shared_R", 0.0001),
                ("1:300:G:A", "shared_S", 0.01),
                ("1:400:A:C", "no_hit_R", 0.5),
                ("rs999", "unresolved_R", None),
            ]
        ]
    )
    eqtl = pd.DataFrame(
        [
            dict(common, variant_id=v, gene=g, pvalue=p)
            for v, g, p in [
                ("1:100:A:G", "gene_X", 0.001),
                ("1:300:G:A", "gene_Y", 0.00001),
                ("1:300:G:A", "gene_Z", 0.01),
            ]
        ]
    )
    caqtl = pd.DataFrame(
        [
            dict(common, variant_id=v, peak=g, pvalue=p)
            for v, g, p in [
                ("1:200:C:T", "peak_X", 0.01),
                ("1:300:G:A", "peak_Y", 0.0001),
                ("1:300:G:A", "peak_Z", 0.001),
            ]
        ]
    )
    return {
        "rfu_qtl": rfu,
        "eqtl": pd.concat([eqtl, eqtl.iloc[[1]]], ignore_index=True),
        "caqtl": pd.concat([caqtl, caqtl.iloc[[2]]], ignore_index=True),
    }


def run(outdir: Path):
    """Export new figures and their prepared tables; leave prior examples intact."""
    import matplotlib.pyplot as plt

    if not Path(scrfu.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()):
        raise RuntimeError("Run with a non-editably installed scRFU")
    if outdir.exists() and any(outdir.iterdir()):
        raise FileExistsError("Choose an empty output directory")
    outdir.mkdir(parents=True, exist_ok=True)
    inputs = synthetic_inputs()
    for layer, table in inputs.items():
        export_table(table, outdir / f"input_{layer}.tsv")
    # Deliberately unavailable, explicitly requested GWAS source. No empty
    # evidence file or negative-test claim is manufactured for it.
    specs = [
        scrfu.tl.RegulatoryEvidenceSource(
            outdir / f"input_{layer}.tsv", layer, "tsv", "GRCh38", "invented", "ref-alt"
        )
        for layer in ("eqtl", "caqtl", "gwas")
    ]
    lookup = scrfu.tl.lookup_regulatory_evidence(
        specs, inputs["rfu_qtl"], chunksize=2, missing_files="record"
    )
    integrated = scrfu.tl.regulatory_triangulation(
        inputs["rfu_qtl"], **lookup.as_triangulation_inputs()
    )
    summary = scrfu.tl.regulatory_overlap_summary(integrated)
    displays = {
        level: scrfu.tl.prepare_regulatory_overlap_plot(summary, level=level)
        for level in ("variant", "variant_rfu", "rfu")
    }
    expected = {"variant": [1, 1, 1, 1], "variant_rfu": [1, 1, 2, 1], "rfu": [0, 0, 2, 1, 2]}
    assert summary.provenance["denominators"] == {"variant": 4, "variant_rfu": 5, "rfu": 5}
    for level, counts in expected.items():
        assert displays[level].counts.n.tolist() == counts
        assert displays[level].counts.denominator.eq(sum(counts)).all()
    assert len(integrated.matched_evidence) == 10
    assert summary.provenance["unresolved_rfu_records"] == 1
    assert summary.rfus.has_gwas.isna().all()
    assert lookup.coverage.loc[lookup.coverage.layer.eq("gwas"), "rows_scanned"].isna().all()
    assert (
        lookup.candidates.loc[lookup.candidates.layer.eq("gwas"), "status"]
        .eq("source_unavailable")
        .all()
    )
    assert (
        integrated.provenance["inputs"]["gwas"]["metadata"]["regulatory_lookup"]["accessed_files"]
        == 0
    )
    assert integrated.credible_set_overlaps.empty

    for name in ("coverage", "qc", "candidates"):
        export_table(getattr(lookup, name), outdir / f"lookup_{name}.tsv")
    for layer, table in lookup.tables.items():
        export_table(table, outdir / f"selected_{layer}.tsv")
    for name in ("variants", "variant_rfu", "rfus", "counts", "coverage"):
        export_table(getattr(summary, name), outdir / f"overlap_{name}.tsv")
    export_table(integrated.matched_evidence, outdir / "matched_evidence.tsv")
    export_table(integrated.unmatched_variants, outdir / "unmatched_variants.tsv")
    for level, prepared in displays.items():
        export_table(prepared.counts, outdir / f"plotted_{level}.tsv")
    audit = {
        "lookup": lookup.provenance,
        "triangulation": integrated.provenance,
        "overlap": summary.provenance,
        "expected_counts": expected,
    }

    locus = scrfu.tl.prepare_regulatory_locus(
        **inputs,
        genome_build="GRCh38",
        chromosome="1",
        start=50,
        end=450,
        rfu_label="shared_R",
        gene="gene_Y",
        peak="peak_Y",
    )
    network = scrfu.tl.prepare_regulatory_network(
        integrated, rfu_labels=inputs["rfu_qtl"].rfu_label.unique().tolist(), max_variants=None
    )
    for name in ("points", "tracks", "coverage"):
        export_table(getattr(locus, name), outdir / f"locus_{name}.tsv")
    for name in ("nodes", "edges", "display_nodes", "display_edges"):
        export_table(getattr(network, name), outdir / f"network_{name}.tsv")
    audit.update(locus=locus.provenance, network=network.provenance)
    (outdir / "audit.json").write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n")
    with plt.rc_context({"font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none"}):
        fig, axes = plt.subplots(3, 1, figsize=(7.8, 10.3), layout="constrained")
        for ax, prepared in zip(axes, displays.values(), strict=True):
            scrfu.pl.regulatory_overlap(prepared, ax=ax)
        fig.suptitle("Synthetic counting units • variants, associations and RFUs", fontsize=12)
        fig.supxlabel(
            "split_R: different-variant union; shared_R/shared_S: same-variant support.\n"
            "RFU ‘neither observed’ includes one resolved no-hit and one unresolved identity.\n"
            "GWAS source unavailable (rows unknown); no negative association test is implied.",
            fontsize=8,
        )
        figures = {"counting_units": fig}
        fig, axes = plt.subplots(3, 1, figsize=(7.8, 6.2), layout="constrained")
        for ax, layer in zip(axes, ("rfu_qtl", "eqtl", "caqtl"), strict=True):
            track = locus.tracks.loc[locus.tracks.layer.eq(layer), "track_id"].item()
            scrfu.pl.regulatory_locus(
                locus, track=track, ax=ax, ylim=(0, 6), variant_guides=["1:300:G:A"], legend=False
            )
        fig.suptitle("Synthetic locus • explicitly shared −log₁₀(p) limits", fontsize=12)
        fig.supxlabel(
            "Guide: caller-selected position 300, not LD or inferred support.\n"
            "Orange: exact ordered RFU–external key overlap, not significance or colocalization.",
            fontsize=8,
        )
        figures["locus_controls"] = fig
        fig, ax = plt.subplots(figsize=(11, 5.8), layout="constrained")
        scrfu.pl.regulatory_network(network, ax=ax, scope_labels=True, fontsize=7)
        ax.set_title("Synthetic association network • explicit identifier scope")
        fig.supxlabel(
            "Reference/source labels name identifier domains, not statistical significance or validated function.\n"
            "Unresolved RFU is isolated; all 11 supplied association edges are shown.",
            fontsize=8,
        )
        figures["network_scopes"] = fig
        for name, fig in figures.items():
            for suffix in ("pdf", "svg", "png"):
                fig.savefig(outdir / f"{name}.{suffix}", dpi=300, bbox_inches="tight")
            plt.close(fig)
    manifest = {
        "synthetic": True,
        "software_version": scrfu.__version__,
        "package_file": scrfu.__file__,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "dependencies": {
            n: importlib.metadata.version(n) for n in ("pandas", "numpy", "matplotlib")
        },
        "settings": {
            "chunksize": 2,
            "missing_files": "record",
            "exact_ordered": True,
            "locus_ylim": [0, 6],
            "variant_guides": ["1:300:G:A"],
            "scope_labels": True,
            "significance_filter": None,
        },
        "files": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(outdir.iterdir())
        },
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    return lookup, summary, displays, locus, network


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    run(parser.parse_args().outdir)
