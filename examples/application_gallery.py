"""Five reproducible applications using only invented data and public scRFU APIs.

Run with installed scRFU[scirpy,mudata,plotting]. Keep the sibling examples
vdj_plotting.py, umap_composition.py and tutorial_scverse_native.py beside this
file when copying it outside a checkout. No real RFU backend or download is used.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
from contextlib import nullcontext
from importlib.metadata import distribution, version
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import Normalize
from umap_composition import synthetic_input
from vdj_plotting import synthetic_receptors

import scrfu

PALETTE = {"mock_rfu_A": "#0072B2", "mock_rfu_B": "#D55E00"}
ORDER = list(PALETTE)
LABELS = {"mock_rfu_A": "Mock A", "mock_rfu_B": "Mock B"}
STYLE = {
    "font.size": 8,
    "axes.titlesize": 9,
    "figure.titlesize": 10,
    "legend.fontsize": 7,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "scrfu-five-applications-synthetic",
}


def receptor_inputs():
    """Reuse the existing twelve-cell gallery, adding a declared mock namespace."""
    rows = synthetic_receptors()
    rows["reference_identity"] = "invented_reference_A"
    data = scrfu.tl.prepare_receptor_plot_data(
        rows,
        chain="TRB",
        unit="cell",
        multi_chain="error",
        productive_only=True,
        qualified_only=True,
        qualification_col="pass_thr",
    )
    return rows, data


def native_panel(data):
    """Consume the existing offline native tutorial's explicitly mock assignment."""
    airr = data.mod["airr"]
    validation = scrfu.tl.validate_scrfu_schema(data)
    obs = airr.obs.rename(columns={"scrfu_rfu_label": "rfu_label"})
    palette = {"mock_RFU1": "#0072B2", "mock_RFU2": "#D55E00", "mock_RFU3": "#009E73"}
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.4), layout="constrained")
    scrfu.pl.rfu_umap(
        airr,
        color="scrfu_rfu_label",
        palette=palette,
        category_order=list(palette),
        ax=axes[0],
        title="A  Native AIRR cell summaries",
        size=60,
        legend_loc="center",
        legend_fontsize=7,
    )
    scrfu.pl.rfu_bar(
        SimpleNamespace(obs=obs),
        groupby="cell_type",
        normalize=False,
        palette=palette,
        rfu_order=list(palette),
        legend=False,
        ax=axes[1],
    )
    axes[0].set_xlabel("Invented coordinate 1")
    axes[0].set_ylabel("Invented coordinate 2")
    axes[1].set_yticks([0, 1, 2])
    axes[1].set_title("B  Qualified unambiguous cells")
    axes[1].tick_params(axis="x", labelrotation=0)
    fig.suptitle("Native scverse — four synthetic cells, mock assignments")
    fig.supxlabel(
        "Invented coordinates; 4/4 cells qualified. Eight source chains retained.", fontsize=8
    )
    tables = {
        "cell_summary": obs,
        "abundance": scrfu.tl.aggregate_rfu(
            SimpleNamespace(obs=obs), groupby="cell_type", normalize=False
        ),
    }
    return (
        fig,
        tables,
        {"schema_validation": validation, "assignment_backend": "synthetic mock only"},
    )


def sequence_panel(rows, data):
    """V/J cell counts and AA+V spectratypes use different explicit units."""
    usage = scrfu.tl.prepare_rfu_vj_usage(data, groupby="rfu_label", group_order=ORDER, top_n=2)
    identities = scrfu.tl.prepare_receptor_plot_data(
        rows,
        chain="TRB",
        unit="receptor",
        identity_cols=["cdr3aa", "v_call"],
        multi_chain="all",
        productive_only=True,
        qualified_only=True,
    )
    spectrum = scrfu.tl.prepare_rfu_cdr3_spectratype(
        identities, groupby="rfu_label", group_order=ORDER
    )
    network = scrfu.tl.prepare_rfu_membership(data, identity_cols=["cdr3aa", "v_call"])
    fig = plt.figure(figsize=(7.1, 5.0), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 0.9])
    axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, :])]
    scrfu.pl.rfu_vj_usage(
        usage, segment="v", normalize=False, ax=axes[0], title="A  Literal V calls; cell counts"
    )
    scrfu.pl.rfu_cdr3_spectratype(
        spectrum, palette=PALETTE, labels=LABELS, ax=axes[1], title="B  Unique AA+V identities"
    )
    scrfu.pl.rfu_membership_network(
        network,
        palette=PALETTE,
        labels=LABELS,
        ax=axes[2],
        title="C  Confirmed mock membership",
        open_singletons=True,
    )
    fig.suptitle("Sequence and repertoire characterization — twelve synthetic cells")
    fig.supxlabel(
        "V denominators: A=7, B=5 cells. AA+V denominators: A=2, B=3 identities.\nMembership geometry is not sequence distance, clonality or shared function.",
        fontsize=8,
    )
    return (
        fig,
        {
            "v_counts": usage.v_counts,
            "vj_literal_pairs": usage.literal_pairs,
            "vj_denominators": usage.denominators.to_frame("cells"),
            "spectratype_counts": spectrum.counts,
            "spectratype_denominators": spectrum.denominators.to_frame("identities"),
            "spectratype_exclusions": spectrum.excluded,
            "spectratype_bins": pd.DataFrame(
                {"left": spectrum.bin_edges[:-1], "right": spectrum.bin_edges[1:]}
            ),
            "spectratype_input_denominators": spectrum.input_denominators.to_frame("identities"),
            "membership_receptors": network.receptors,
            "membership_rfus": network.rfus,
            "membership_edges": network.edges,
        },
        {
            "preparation": data.audit,
            "vj": usage.audit,
            "spectratype": spectrum.audit,
            "membership": network.audit,
        },
    )


def longitudinal_panel(rows, data):
    """Compare identity definitions within the same observed donor/visit design."""
    design = rows[["donor", "visit"]].drop_duplicates()
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.4), layout="constrained")
    tables, audits = {"observed_design": design}, {}
    for name, columns, ax, title in zip(
        ["receptor", "rfu"],
        [["cdr3aa", "v_call"], ["rfu_label"]],
        axes,
        ["A  Observed AA+V identity", "B  Frozen mock RFU label"],
        strict=True,
    ):
        result = scrfu.tl.prepare_rfu_longitudinal_presence(
            data,
            sample_col="visit",
            sample_order=["before", "after"],
            donor_col="donor",
            identity_cols=columns,
            sample_metadata=design,
        )
        scrfu.pl.rfu_longitudinal_presence(
            result, donor="invented_donor_a", style="alluvial", title=title, ax=ax
        )
        union = result.presence_flows.loc[
            result.presence_flows.donor.eq("invented_donor_a"), "denominator"
        ].iloc[0]
        ax.set_ylabel(f"Detected identity union (n={union:g})")
        tables[f"{name}_flows"] = result.presence_flows
        tables[f"{name}_denominators"] = result.denominators
        tables[f"{name}_observed"] = result.observed
        for donor, matrix in result.matrices.items():
            tables[f"{name}_{donor}_counts"] = matrix
        audits[name] = result.audit
    fig.suptitle("Longitudinal measurement — one invented donor, two observed visits")
    fig.supxlabel(
        "Three qualified cells at each visit; ribbons count distinct identities in each union.\nHatched bar segments: identity not detected at that observed visit.\nShared RFU presence does not establish clonal persistence or biological equivalence.",
        fontsize=8,
    )
    return fig, tables, audits


def context_panel():
    """Display supplied labels on invented coordinates; no RNA fitting or prediction."""
    xy, rows = synthetic_input()
    rows["source_state"] = ["mock state 1", "mock state 2"] * 36
    rows["pass_thr"] = True  # A declared mock status, never inferred from saved_score.
    coupling = scrfu.tl.rfu_phenotype_coupling(
        rows, phenotype_key="source_state", assignment_policy="threshold_pass"
    )
    palette = {"mock_A": "#0072B2", "mock_B": "#D55E00", "mock_C": "#009E73"}
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 3.4), layout="constrained")
    for ax, color, colors, title in [
        (
            axes[0],
            "source_state",
            {"mock state 1": "#CC79A7", "mock state 2": "#009E73"},
            "A  Supplied cell states",
        ),
        (axes[1], "rfu_label", palette, "B  Mock RFUs"),
    ]:
        scrfu.pl.rfu_umap(
            coordinates=xy,
            metadata=rows,
            cell_col="cell_id",
            color=color,
            palette=colors,
            ax=ax,
            title=title,
            size=8,
            legend_fontsize=6,
            legend_loc="upper center",
            legend_bbox_to_anchor=(0.5, -0.45),
        )
        ax.set_xlabel("Invented coordinate 1")
        ax.set_ylabel("Invented coordinate 2")
        ax.set_xlim(xy.x.min() - 0.3, xy.x.max() + 0.3)
        ax.set_ylim(xy.y.min() - 0.3, xy.y.max() + 0.3)
    scrfu.pl.rfu_phenotype_heatmap(
        coupling,
        phenotype_col="source_state",
        value_col="phenotype_specific_proportion",
        norm=Normalize(0, 1),
        cmap="cividis",
        ax=axes[2],
    )
    axes[2].set_title("C  Within-RFU cell fraction")
    axes[2].set_xlabel("Source state")
    axes[2].set_xticklabels(["State 1", "State 2"], rotation=0)
    axes[2].images[0].colorbar.set_label("Cell fraction")
    fig.suptitle("Transcriptional context recipe — 72 entirely synthetic cells")
    fig.supxlabel(
        "Invented coordinates and state labels; no expression values or biological UMAP.\nEach RFU: 24 cells, 12 in each state. Descriptive composition, not state prediction.",
        fontsize=8,
    )
    return (
        fig,
        {"coordinates": xy, "cell_metadata": rows, "coupling": coupling},
        {
            "unit": "cell",
            "coordinates": "invented; seed 20261204",
            "qualification": "all explicitly mock True",
            "expression_analysis": "none",
        },
    )


def regulatory_inputs():
    """Two exact invented variants support different layers for one mock RFU."""
    shared = {"genome_build": "GRCh38", "source": "invented evidence", "release": "synthetic-v1"}
    rfu = pd.DataFrame(
        {"variant_id": ["1:101:A:G", "1:202:C:T"], "rfu_label": "mock_rfu_A", **shared}
    )
    eqtl = pd.DataFrame({"variant_id": ["1:101:A:G"], "gene": ["mock_gene"], **shared})
    caqtl = pd.DataFrame({"variant_id": ["1:202:C:T"], "peak": ["mock_peak"], **shared})
    return rfu, eqtl, caqtl


def regulatory_panel():
    """Show RFU unions beside exact variant support, never a cross-variant chain."""
    rfu, eqtl, caqtl = regulatory_inputs()
    result = scrfu.tl.regulatory_triangulation(
        rfu, eqtl=eqtl, caqtl=caqtl, allow_allele_reversal=False
    )
    variants = result.harmonized_rfu_qtl.set_index("variant_key")[["has_eqtl", "has_caqtl"]].astype(
        int
    )
    variants.columns = pd.Index(["eQTL", "caQTL"], name="Supplied layer")
    variants.index.name = "Exact variant; GRCh38"
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.4), layout="constrained")
    norm = Normalize(0, 1)
    scrfu.pl.regulatory_evidence_heatmap(
        result, norm=norm, cmap="cividis", ax=axes[0], colorbar=False
    )
    axes[0].set_title("A  RFU union across variants")
    scrfu.pl.rfu_metric_heatmap(
        variants.T,
        top_n=None,
        norm=norm,
        cmap="cividis",
        value_label="Supplied support (0/1)",
        ax=axes[1],
    )
    axes[1].set_title("B  Separate exact-variant support")
    axes[1].images[0].colorbar.set_ticks([0, 1])
    fig.suptitle("Regulatory-QTL integration — entirely invented evidence")
    fig.supxlabel(
        "One RFU has eQTL and caQTL support at different variants; no variant has both.\nZero is no supplied support, not a negative test. No colocalization or causal inference.",
        fontsize=8,
    )
    return (
        fig,
        {
            "input_rfu_qtl": rfu,
            "input_eqtl": eqtl,
            "input_caqtl": caqtl,
            "rfu_summary": result.rfu_summary,
            "variant_support": variants,
            "matched_evidence": result.matched_evidence,
        },
        result.provenance,
    )


def write_table(table, path):
    """JSON arrays preserve tuple-valued identities; no delimiter-based encoding."""
    table = table.reset_index().copy()
    for col in table:
        table[col] = table[col].map(
            lambda value: json.dumps(list(value)) if isinstance(value, tuple) else value
        )
    table.to_csv(path, sep="\t", index=False)


def render_gallery(outdir: Path):
    """Export figures, their prepared tables, input hashes and software provenance."""
    import mudata as md
    from tutorial_scverse_native import run

    package = distribution("scrfu")
    if not Path(scrfu.__file__).resolve().is_relative_to(Path(package.locate_file("")).resolve()):
        raise RuntimeError("Use non-editable installed scRFU, without source-path injection.")
    outdir.mkdir(parents=True, exist_ok=False)
    # MuData 0.3 exposes this transition option; 0.4 uses modality-local metadata
    # by default and removed set_options. Never require the removed interface.
    legacy_options = getattr(md, "set_options", None)
    with legacy_options(pull_on_update=False) if legacy_options else nullcontext():
        saved = run(outdir / "synthetic_native")
        native = md.read_h5mu(saved)
    plt.close("all")  # The reused offline tutorial also creates a Scanpy figure.
    rows, data = receptor_inputs()
    rows.to_csv(outdir / "synthetic_receptors.tsv", sep="\t", index=False)
    manifest = {
        "synthetic": True,
        "software": {
            name: version(name)
            for name in ["scrfu", "pandas", "numpy", "matplotlib", "anndata", "mudata", "scirpy"]
        },
        "python": platform.python_version(),
        "mudata_metadata_mode": "explicit pull_on_update=False"
        if legacy_options
        else "library default; legacy option unavailable",
        "assignment": "explicit mock backend in offline native tutorial only; no real RFU execution",
        "source_commit": json.loads(package.read_text("direct_url.json") or "{}")
        .get("vcs_info", {})
        .get("commit_id", "unknown"),
        "reference": "invented namespaces only; not a biological RFU reference",
        "style": STYLE,
        "script_hashes": {
            name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in [
                "application_gallery.py",
                "vdj_plotting.py",
                "umap_composition.py",
                "tutorial_scverse_native.py",
            ]
        },
        "applications": {},
    }
    with plt.rc_context(STYLE):
        for name, draw in [
            ("native", lambda: native_panel(native)),
            ("sequence", lambda: sequence_panel(rows, data)),
            ("longitudinal", lambda: longitudinal_panel(rows, data)),
            ("context", context_panel),
            ("regulatory", regulatory_panel),
        ]:
            fig, tables, audit = draw()
            for suffix in ["pdf", "svg", "png"]:
                metadata = (
                    {"Date": None}
                    if suffix == "svg"
                    else {"CreationDate": None, "ModDate": None}
                    if suffix == "pdf"
                    else None
                )
                fig.savefig(outdir / f"{name}.{suffix}", dpi=220, metadata=metadata)
            for key, table in tables.items():
                write_table(table, outdir / f"{name}_{key}.tsv")
            manifest["applications"][name] = {
                "audit": audit,
                "figure_inches": list(fig.get_size_inches()),
                "tables": list(tables),
            }
            plt.close(fig)
    # Native tutorial scratch assets are explicitly synthetic, never distribution inputs.
    manifest["outputs"] = {
        str(p.relative_to(outdir)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(outdir.rglob("*"))
        if p.is_file()
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path)
    render_gallery(parser.parse_args().outdir)
