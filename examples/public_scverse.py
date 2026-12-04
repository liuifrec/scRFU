"""Helpers for the reader notebook: a pinned public 128-cell demonstration.

No data/model assets are packaged here. Saved and external-backend modes are
explicit; neither mode can fall back to fabricated assignments. See the notebook
and docs/public_scverse_notebook.md for acquisition, units and attribution.
"""

from __future__ import annotations

import hashlib
import json
import platform
from importlib.metadata import distribution
from pathlib import Path
from types import SimpleNamespace

import awkward as ak
import matplotlib.pyplot as plt
import mudata as md
import numpy as np
import pandas as pd

import scrfu

SOURCE_SHA256 = "a28195a12c9758ac738d3583626694020059d8c33691354ccfa6403110ced566"
REFERENCE_IDENTITY = "sha256:5ea34fbc59ee64f9703911c153006e7b9a35c8b0e12339975cc6e1209cf74395"
SOURCE_URL = "https://ndownloader.figshare.com/files/39541225"
SOURCE_DOI = "10.6084/m9.figshare.22249894.v2"
IDENTITY = ("cdr3aa", "v_call")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require_installed_package() -> None:
    installed_root = Path(distribution("scrfu").locate_file("")).resolve()
    if not Path(scrfu.__file__).resolve().is_relative_to(installed_root):
        raise RuntimeError("Install scRFU non-editably; do not import checkout src via PYTHONPATH.")


def validate_saved(saved, manifest: dict, source_hash: str, output_hash: str) -> dict:
    """Verify matching files, native chain/reference schema and saved policy."""
    if manifest.get("input_sha256") != source_hash:
        raise ValueError("Saved manifest does not match the supplied source input hash.")
    if manifest.get("output_sha256") != output_hash:
        raise ValueError("Saved manifest does not match the supplied assignment file hash.")
    check = scrfu.tl.validate_scrfu_schema(saved)
    if check["reference_identity"] != REFERENCE_IDENTITY:
        raise ValueError("Saved assignments use a different or unverified RFU reference.")
    if manifest.get("reference_identity") != check["reference_identity"]:
        raise ValueError("Saved manifest and native reference identifiers disagree.")
    parameters = manifest.get("assignment_parameters", {})
    native = saved.mod["airr"].uns["scrfu"]
    for observed, expected, label in [
        (parameters.get("mode"), "standard", "mode"),
        (parameters.get("threshold"), 0.6, "threshold"),
        (parameters.get("summary_policy"), "ambiguity_aware", "summary policy"),
        (native.get("assignment_mode"), "standard", "native mode"),
        (native.get("threshold"), 0.6, "native threshold"),
        (native.get("summary_policy"), "ambiguity_aware", "native summary policy"),
    ]:
        if observed != expected:
            raise ValueError(f"Unexpected saved {label}: {observed!r}.")
    return check


def load_example(
    source: Path,
    *,
    mode: str,
    saved: Path | None = None,
    saved_manifest: Path | None = None,
    rfu_dir: Path | None = None,
    workdir: Path | None = None,
):
    """Select first 128 source GEX cells; reuse verified assignments or call RFU explicitly."""
    require_installed_package()
    if mode not in {"saved", "fresh"}:
        raise ValueError("Choose mode='saved' or mode='fresh'; there is no mock mode.")
    if sha256(source) != SOURCE_SHA256:
        raise ValueError("Source checksum differs from the pinned public dataset.")
    raw = md.read_h5mu(source)
    if not {"gex", "airr"}.issubset(raw.mod):
        raise ValueError("The public input must contain gex and airr modalities.")
    ids = raw.mod["gex"].obs_names[:128]
    if not ids.is_unique or not raw.mod["airr"].obs_names.is_unique:
        raise ValueError("Source cell identifiers must be unique.")
    if not ids.isin(raw.mod["airr"].obs_names).all():
        raise ValueError("Source GEX cells are not all present in AIRR; no join is inferred.")
    gex, airr = raw.mod["gex"][ids].copy(), raw.mod["airr"][ids].copy()
    if "X_umap_orig" not in gex.obsm:
        raise ValueError("The source embedding is missing; no embedding will be fitted.")
    source_chains = ak.to_list(airr.obsm["airr"])
    provenance = {
        "mode": mode,
        "input_sha256": sha256(source),
        "source_doi": SOURCE_DOI,
        "source_url": SOURCE_URL,
        "selection": "first 128 source GEX observations in saved order",
        "source_cells": raw.mod["gex"].n_obs,
        "selected_cells": len(ids),
        "source_population": "Scirpy's 3k TCR-containing-cell subset; not all RNA cells",
    }
    if mode == "saved":
        if saved is None or saved_manifest is None:
            raise ValueError("Saved mode requires an assignment H5MU and its matching manifest.")
        prior = md.read_h5mu(saved)
        manifest = json.loads(saved_manifest.read_text())
        validate_saved(prior, manifest, sha256(source), sha256(saved))
        if not ids.isin(prior.mod["airr"].obs_names).all():
            raise ValueError("Saved assignments lack selected source cells.")
        airr = prior.mod["airr"][ids].copy()
        if ak.to_list(airr.obsm["airr"]) != source_chains:
            raise ValueError("Source and saved AIRR chains disagree in identity/order.")
        provenance.update(
            saved_manifest_sha256=sha256(saved_manifest),
            saved_assignment_sha256=sha256(saved),
            saved_execution_version=str(airr.uns["scrfu"].get("software_version", "unknown")),
        )
    data = md.MuData({"gex": gex, "airr": airr})
    if mode == "fresh":
        if rfu_dir is None or workdir is None:
            raise ValueError("Fresh mode requires explicit external rfu_dir and workdir.")
        scrfu.tl.assign_rfu(
            data,
            rfu_dir=rfu_dir,
            mode="standard",
            threshold=0.6,
            cell_summary=True,
            summary_policy="ambiguity_aware",
            chunk_size=5000,
            max_workers=1,
            resume=False,
            workdir=workdir,
        )
        if ak.to_list(data.mod["airr"].obsm["airr"]) != source_chains:
            raise RuntimeError("Assignment changed source AIRR records.")
        provenance["saved_execution_version"] = scrfu.__version__
    check = scrfu.tl.validate_scrfu_schema(data)
    if check["reference_identity"] != REFERENCE_IDENTITY:
        raise ValueError(
            "The external reference does not match this tutorial's verified reference."
        )
    provenance.update(reference_identity=check["reference_identity"], native_validation=check)
    return data, provenance


def prepare_views(data):
    """Separate all-cell coverage, unambiguous cell summaries and all-chain receptor summaries."""
    airr, gex = data.mod["airr"], data.mod["gex"]
    if not airr.obs_names.equals(gex.obs_names):
        raise ValueError("Explicit AIRR/GEX observation order must match.")
    metadata = airr.obs.copy()
    metadata["source"] = gex.obs["source"].reindex(metadata.index)
    status = metadata["scrfu_summary_status"].astype(object)
    status = status.where(status.ne("unambiguous"), metadata["scrfu_assignment_status"])
    metadata["display_status"] = status.fillna("unverified")
    coverage = (
        metadata.display_status.value_counts(dropna=False).rename_axis("status").to_frame("cells")
    )
    coverage["denominator_cells"] = len(metadata)
    metadata["rfu_label"] = metadata.scrfu_rfu_label.where(metadata.scrfu_threshold_pass.eq(True))
    by_source = metadata.groupby("source", observed=True).size().rename("all_cells").to_frame()
    by_source["qualified_unambiguous_cells"] = metadata.groupby(
        "source", observed=True
    ).rfu_label.count()
    abundance = scrfu.tl.aggregate_rfu(SimpleNamespace(obs=metadata), "source", normalize=False)
    order = list(abundance.sum(axis=0).sort_values(ascending=False).head(3).index)
    palette = dict(zip(order, ["#0072B2", "#D55E00", "#009E73"], strict=False))
    # Multiple chains are retained explicitly for unique AA+V receptor weighting.
    prepared = scrfu.tl.prepare_receptor_plot_data(
        data,
        chain="TRB",
        productive_only=True,
        qualified_only=True,
        qualification_col="threshold_pass",
        multi_chain="all",
        unit="receptor",
        identity_cols=IDENTITY,
    )
    membership = scrfu.tl.prepare_rfu_membership(prepared, identity_cols=IDENTITY)
    selected = scrfu.tl.prepare_receptor_plot_data(
        prepared.rows.loc[
            prepared.rows.rfu_label.isin(order),
            [
                "cell_id",
                "input_row_id",
                "chain",
                "productive",
                "cdr3aa",
                "v_call",
                "rfu_label",
                "threshold_pass",
                "reference_identity",
            ],
        ],
        chain="TRB",
        productive_only=True,
        qualified_only=True,
        qualification_col="threshold_pass",
        multi_chain="all",
        unit="receptor",
        identity_cols=IDENTITY,
    )
    spectra = scrfu.tl.prepare_rfu_cdr3_spectratype(
        selected, groupby="rfu_label", group_order=order
    )
    embedding = scrfu.tl.prepare_rfu_embedding(
        coordinates=pd.DataFrame(gex.obsm["X_umap_orig"], index=gex.obs_names),
        metadata=metadata,
    )
    return SimpleNamespace(
        metadata=metadata,
        coverage=coverage,
        by_source=by_source,
        abundance=abundance,
        order=order,
        palette=palette,
        prepared=prepared,
        membership=membership,
        spectra=spectra,
        embedding=embedding,
    )


def plot_views(views):
    """Compose existing public APIs; original coordinates are reused in both UMAP panels."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), layout="constrained")
    scrfu.pl.rfu_umap(
        views.embedding,
        color="display_status",
        size=16,
        legend_fontsize=7,
        ax=axes[0, 0],
        title="Saved assignment / summary status",
    )
    scrfu.pl.rfu_umap(
        views.embedding,
        highlight=views.order,
        palette=views.palette,
        size=12,
        highlight_size=26,
        ax=axes[0, 1],
        title="Three RFUs by qualified unambiguous cell count",
    )
    xy = views.embedding.coordinates
    for ax in axes[0]:
        ax.set_xlim(xy[:, 0].min() - 1, xy[:, 0].max() + 1)
        ax.set_ylim(xy[:, 1].min() - 1, xy[:, 1].max() + 1)
    scrfu.pl.rfu_bar(
        SimpleNamespace(obs=views.metadata),
        "source",
        top_n=len(views.order),
        normalize=False,
        palette=views.palette,
        rfu_order=views.order,
        ax=axes[1, 0],
    )
    axes[1, 0].set_title("Cell summary: all selected source groups")
    axes[1, 0].set_ylabel("Qualified unambiguous cells")
    axes[1, 0].tick_params(axis="x", rotation=0)
    scrfu.pl.rfu_cdr3_spectratype(
        views.spectra,
        palette=views.palette,
        ax=axes[1, 1],
        title="All qualified TRB chains; unique AA+V weighting",
    )
    fig.suptitle(
        "128 public Wu2020 example cells • saved RNA coordinates • descriptive demonstration",
        fontsize=11,
    )
    return fig


def export_review(data, views, provenance, figure, outdir: Path) -> dict:
    """Export the exact prepared quantities, annotated object and reload checks."""
    outdir.mkdir(parents=True, exist_ok=False)
    with plt.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
        for extension in ("pdf", "svg", "png"):
            figure.savefig(outdir / f"public_scverse.{extension}", dpi=300, bbox_inches="tight")
    for name, table in {
        "coverage": views.coverage,
        "coverage_by_source": views.by_source,
        "cell_abundance": views.abundance,
        "rfu_membership_summary": views.membership.rfus,
        "spectratype_counts": views.spectra.counts,
        "spectratype_denominators": views.spectra.denominators.to_frame("denominator"),
        "spectratype_exclusions": views.spectra.excluded,
    }.items():
        table.to_csv(outdir / f"{name}.tsv", sep="\t", index=True)
    annotated = outdir / "annotated.h5mu"
    data.write_h5mu(annotated)
    reloaded = md.read_h5mu(annotated)
    validation = scrfu.tl.validate_scrfu_schema(reloaded)
    if validation != scrfu.tl.validate_scrfu_schema(data):
        raise RuntimeError("Reloaded schema differs.")
    for key in ("airr", "scrfu"):
        if ak.to_list(reloaded.mod["airr"].obsm[key]) != ak.to_list(data.mod["airr"].obsm[key]):
            raise RuntimeError(f"Reloaded {key} chain records differ.")
    np.testing.assert_array_equal(
        reloaded.mod["gex"].obsm["X_umap_orig"], data.mod["gex"].obsm["X_umap_orig"]
    )
    for modality in ("gex", "airr"):
        pd.testing.assert_index_equal(
            reloaded.mod[modality].obs_names, data.mod[modality].obs_names
        )
    manifest = dict(
        provenance,
        scrfu_version=scrfu.__version__,
        python_version=platform.python_version(),
        assignment_parameters={
            "mode": "standard",
            "threshold": 0.6,
            "summary_policy": "ambiguity_aware",
        },
        output_sha256=sha256(annotated),
        reload_validation=validation,
        counting_units={
            "coverage": "all selected cells",
            "abundance": "qualified unambiguous cells",
            "spectratype": "unique observed AA+V identities per RFU",
        },
        identity_cols=list(IDENTITY),
        selected_rfus=views.order,
        selection_rule="top 3 by qualified unambiguous cell count using the existing abundance ranking; exact labels recorded",
        preparation_audit=views.prepared.audit,
        spectratype_audit=views.spectra.audit,
        biological_inference="none; not paired-chain clonotypes or antigen-specificity validation",
        artifacts={p.name: sha256(p) for p in outdir.iterdir() if p.is_file()},
    )
    (outdir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n"
    )
    return manifest
