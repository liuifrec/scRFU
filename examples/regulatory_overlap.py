"""Three counting units for entirely synthetic regulatory evidence.

Run this source-checkout script with an installed scrfu[plotting] from any
working directory. No source-path injection, backend assignment or downloads.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path

import pandas as pd

import scrfu


def synthetic_inputs():
    """Invented associations: RFU A spans variants; B/C share one supported key."""
    common = {"genome_build": "GRCh38", "source": "invented", "beta": 0.1, "effect_allele": "G"}
    rfu = pd.DataFrame(
        [
            dict(common, variant_id=v, rfu_label=r, reference_identity="invented_reference")
            for v, r in [
                ("1:10:A:G", "mock_A"),
                ("1:20:A:G", "mock_A"),
                ("1:30:A:G", "mock_B"),
                ("1:30:A:G", "mock_C"),
                ("rs999", "mock_D"),
            ]
        ]
    )
    eqtl = pd.DataFrame(
        [
            dict(common, variant_id=v, gene=g, pip=p, independent=c)
            for v, g, p, c in [
                ("1:10:A:G", "gene_X", 0.99, False),
                ("1:30:A:G", "gene_Y", 0.2, True),
                ("1:30:A:G", "gene_Z", None, False),
            ]
        ]
    )
    caqtl = pd.DataFrame(
        [
            dict(common, variant_id=v, peak=g, pip=p, independent=c)
            for v, g, p, c in [
                ("1:20:A:G", "peak_X", 0.2, True),
                ("1:30:A:G", "peak_Y", 0.99, False),
                ("1:30:A:G", "peak_Z", 0.99, True),
            ]
        ]
    )
    return {
        "rfu_qtl": rfu,
        "eqtl": pd.concat([eqtl, eqtl.iloc[[0]]], ignore_index=True),
        "caqtl": pd.concat([caqtl, caqtl.iloc[[1]]], ignore_index=True),
    }


def run(outdir: Path):
    """Export prepared results, editable figures and a hashed synthetic manifest."""
    import matplotlib
    import matplotlib.pyplot as plt

    if outdir.exists() and any(outdir.iterdir()):
        raise FileExistsError("Choose an empty output directory")
    outdir.mkdir(parents=True, exist_ok=True)
    inputs = synthetic_inputs()
    result = scrfu.tl.regulatory_triangulation(**inputs)
    overlap = scrfu.tl.regulatory_overlap_summary(result, conditional_col="independent")
    # Expectations are enumerated from the invented input above, not generated
    # by the summary implementation. They are unrelated to manuscript counts.
    assert overlap.provenance["denominators"] == {"variant": 3, "variant_rfu": 4, "rfu": 4}
    assert overlap.provenance["included_matched_pairs"] == 10
    assert overlap.rfus.set_index("rfu_label").same_variant_eqtl_caqtl.to_dict() == {
        "mock_A": False,
        "mock_B": True,
        "mock_C": True,
        "mock_D": False,
    }
    for layer, frame in inputs.items():
        frame.to_csv(outdir / f"input_{layer}.tsv", sep="\t", index=False)
    for name in ("variants", "variant_rfu", "rfus", "counts", "coverage"):
        getattr(overlap, name).to_csv(outdir / f"{name}.tsv", sep="\t", index=False)
    result.matched_evidence.to_csv(outdir / "matched_evidence.tsv", sep="\t", index=False)
    result.unmatched_variants.to_csv(outdir / "unmatched_variants.tsv", sep="\t", index=False)
    (outdir / "audit.json").write_text(
        json.dumps(overlap.provenance, indent=2, allow_nan=False) + "\n"
    )
    categories = ["eqtl_only", "caqtl_only", "same_variant_eqtl_caqtl", "neither_eqtl_caqtl"]
    labels = ["eQTL only", "caQTL only", "Both at same variant", "Neither observed"]
    with plt.rc_context({"font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none"}):
        fig, axes = plt.subplots(
            1,
            3,
            figsize=(10.6, 3.5),
            layout="constrained",
            gridspec_kw={"width_ratios": [1, 1, 1.45]},
        )
        for ax, scope, title, denominator in zip(
            axes[:2],
            ["variant", "variant_rfu"],
            ["A  Genomic variants", "B  Variant–RFU associations"],
            [3, 4],
            strict=True,
        ):
            selected = (
                overlap.counts.loc[overlap.counts.level.eq(scope)]
                .set_index("metric")
                .loc[categories, "n"]
            )
            matrix = pd.DataFrame(
                [selected.to_numpy(dtype=int)], index=[f"Count / {denominator}"], columns=labels
            )
            scrfu.pl.rfu_metric_heatmap(
                matrix,
                ax=ax,
                top_n=None,
                cmap="cividis",
                vmin=0,
                vmax=2,
                colorbar=False,
                value_label="Observed count",
            )
            ax.set_title("")
            ax.set_title(title, loc="left")
            ax.set_ylabel("")
            ax.set_xlabel(f"Denominator: {denominator}")
            ax.tick_params(axis="x", labelrotation=0)
            for i, value in enumerate(selected):
                ax.text(
                    0,
                    i,
                    str(value),
                    ha="center",
                    va="center",
                    fontsize=10,
                    color="white" if value == 0 else "black",
                )
        matrix = overlap.rfus.set_index("rfu_label")[
            ["has_eqtl", "has_caqtl", "same_variant_eqtl_caqtl"]
        ].astype(int)
        matrix.columns = ["eQTL\nunion", "caQTL\nunion", "Same-variant\nboth"]
        scrfu.pl.rfu_metric_heatmap(
            matrix.T,
            ax=axes[2],
            top_n=None,
            cmap="cividis",
            vmin=0,
            vmax=1,
            colorbar=False,
            value_label="Observed support (0/1)",
        )
        axes[2].set_title("")
        axes[2].set_title("C  RFU coverage (4 RFUs)", loc="left")
        axes[2].set_xlabel("")
        axes[2].set_ylabel("")
        axes[2].tick_params(axis="x", labelrotation=0)
        axes[2].set_yticklabels(["mock_A", "mock_B", "mock_C", "mock_D (unresolved)"])
        for i in range(len(matrix)):
            for j in range(3):
                axes[2].text(
                    j,
                    i,
                    str(matrix.iloc[i, j]),
                    ha="center",
                    va="center",
                    color="black" if matrix.iloc[i, j] else "white",
                )
        fig.suptitle("Synthetic regulatory evidence • exact ordered variant matches", fontsize=12)
        fig.supxlabel(
            "Invented inputs. GWAS not supplied. Evidence presence does not establish significance or colocalization.",
            fontsize=8,
        )
        for extension in ("pdf", "svg", "png"):
            fig.savefig(outdir / f"regulatory_overlap.{extension}", dpi=300, bbox_inches="tight")
        plt.close(fig)
    manifest = {
        "synthetic": True,
        "software_version": scrfu.__version__,
        "package_file": scrfu.__file__,
        "dependencies": {
            k: importlib.metadata.version(k) for k in ("pandas", "numpy", "matplotlib")
        },
        "matplotlib_backend": matplotlib.get_backend(),
        "counting_units": [
            "unique resolved genomic variant",
            "unique resolved variant–RFU association",
            "RFU including unresolved records",
        ],
        "reference_status": overlap.provenance["rfu_reference"],
        "qualification_or_significance_filter": None,
        "genome_build": "GRCh38",
        "figure_size_inches": [10.6, 3.5],
        "interpretation": "A has support at different variants; B and C have same-variant support. D has unresolved identity, not a negative test. GWAS was not supplied. No causality or colocalization inference.",
        "files": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(outdir.iterdir())
        },
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    return overlap


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path)
    run(parser.parse_args().outdir)
