from __future__ import annotations

from collections.abc import Mapping, Sequence
from copy import copy
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from ._vdj_plots import (
    rfu_cdr3_spectratype,
    rfu_longitudinal_presence,
    rfu_membership_network,
    rfu_umap,
    rfu_vj_usage,
)
from .downstream import RFUOverlapResult, RFUPseudobulkResult
from .regulatory import RegulatoryTriangulationResult
from .regulatory_locus import RegulatoryLocusResult
from .regulatory_network import RegulatoryNetworkResult
from .regulatory_overlap_plot import RegulatoryOverlapPlot, prepare_regulatory_overlap_plot
from .regulatory_summary import RegulatoryOverlapSummary
from .summary import aggregate_rfu
from .vdjdb import AntigenPermutationResult

if TYPE_CHECKING:
    from matplotlib.axes import Axes
else:
    Axes = Any


def _get_ax(ax: Axes | None, **subplot_kwargs: Any) -> Axes:
    if ax is not None:
        return ax
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError(
            "Plotting requires matplotlib; install scRFU with `pip install scrfu[plotting]`."
        ) from exc
    _, ax = plt.subplots(**subplot_kwargs)
    return ax


def _heatmap(
    table: pd.DataFrame,
    *,
    ax: Axes,
    title: str,
    xlabel: str,
    ylabel: str,
    colorbar_label: str,
    cmap: Any = None,
    norm: Any = None,
    vmin: float | None = None,
    vmax: float | None = None,
    colorbar: bool = True,
    cax: Axes | None = None,
) -> Axes:
    if cax is not None and (not colorbar or cax is ax or cax.figure is not ax.figure):
        raise ValueError("cax requires colorbar=True and a separate Axes in the plot's figure.")
    if norm is not None:
        from matplotlib.cbook import CallbackRegistry
        from matplotlib.colors import Normalize

        if not isinstance(norm, Normalize):
            raise ValueError("norm must be a Matplotlib Normalize instance.")
        if vmin is not None or vmax is not None:
            raise ValueError("Use norm or vmin/vmax, not both.")
        norm = copy(norm)
        norm.callbacks = CallbackRegistry(signals=["changed"])
    image = ax.imshow(
        table.to_numpy(dtype=float, na_value=np.nan),
        aspect="auto",
        interpolation="nearest",
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
    )
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_xticks(np.arange(table.shape[1]))
    ax.set_xticklabels(table.columns.astype(str), rotation=90)
    ax.set_yticks(np.arange(table.shape[0]))
    ax.set_yticklabels(table.index.astype(str))
    if colorbar:
        ax.figure.colorbar(image, ax=ax, cax=cax, label=colorbar_label)
    return ax


def _display_order(order: Sequence[Any] | None, observed: pd.Index, name: str) -> list[Any]:
    if order is None:
        return list(observed)
    declared = pd.Index(list(order), tupleize_cols=False)
    if (
        not declared.is_unique
        or len(declared) != len(observed)
        or not observed.isin(declared).all()
        or not declared.isin(observed).all()
    ):
        raise ValueError(f"{name} must list each displayed identifier exactly once.")
    return list(declared)


def _select_top_columns(table: pd.DataFrame, top_n: int) -> pd.DataFrame:
    if table.empty or table.shape[1] == 0:
        return table

    top_n = max(int(top_n), 1)
    top = table.sum(axis=0).sort_values(ascending=False).head(top_n).index
    return table.loc[:, list(top)]


def _draw_empty(ax: Axes, title: str, ylabel: str) -> Axes:
    ax.set_title(title)
    ax.set_xlabel("RFU")
    ax.set_ylabel(ylabel)
    ax.text(0.5, 0.5, "No assigned RFU labels", transform=ax.transAxes, ha="center", va="center")
    return ax


def rfu_bar(
    adata: Any,
    groupby: str,
    top_n: int = 20,
    normalize: bool = True,
    ax: Axes | None = None,
    *,
    palette: Mapping[Any, Any] | None = None,
    rfu_order: Sequence[Any] | None = None,
    group_order: Sequence[Any] | None = None,
    legend: bool = True,
) -> Axes:
    """
    Plot a grouped bar chart of the most abundant RFUs across groups.

    Optional orders are permutations of displayed identifiers after top-N
    selection; they never add observations or change the complete assigned-row
    normalization denominator. Palette keys are literal RFU identifiers and
    must cover displayed RFUs (extra keys are allowed). Defaults retain pandas'
    color cycle. Share an explicit palette with the VDJ plots for common colors.
    ``legend=False`` permits a caller-managed figure legend. Return the plot Axes.
    """
    ax = _get_ax(ax)
    table = aggregate_rfu(adata, groupby=groupby, normalize=normalize)
    table = _select_top_columns(table, top_n=top_n)

    ylabel = "Proportion" if normalize else "Count"
    if table.empty or table.shape[1] == 0:
        return _draw_empty(ax, "RFU abundance by group", ylabel)

    table = table.loc[
        _display_order(group_order, table.index, "group_order"),
        _display_order(rfu_order, table.columns, "rfu_order"),
    ]
    options = {}
    if palette is not None:
        missing = [key for key in table.columns if key not in palette]
        if missing:
            raise ValueError(f"palette is missing displayed RFU identifiers: {missing!r}")
        options["color"] = [palette[key] for key in table.columns]
    table.plot(kind="bar", ax=ax, legend=legend, **options)
    ax.set_title("RFU abundance by group")
    ax.set_xlabel(groupby)
    ax.set_ylabel(ylabel)
    if legend:
        ax.legend(title="RFU", frameon=False)
    return ax


def rfu_heatmap(
    adata: Any,
    groupby: str,
    top_n: int = 50,
    normalize: bool = True,
    ax: Axes | None = None,
    *,
    cmap: Any = None,
    norm: Any = None,
    vmin: float | None = None,
    vmax: float | None = None,
    colorbar: bool = True,
    cax: Axes | None = None,
) -> Axes:
    """
    Plot a group-by-RFU heatmap for the most abundant RFUs.

    Optional cmap/norm or vmin/vmax control comparable panels. The norm is copied;
    supply explicit limits to share a scale. ``colorbar=False`` suppresses the
    bar; cax optionally supplies a separate same-figure colorbar Axes. Default
    scaling is still based on displayed values. Return the plot Axes.
    """
    ax = _get_ax(ax)
    table = aggregate_rfu(adata, groupby=groupby, normalize=normalize)
    table = _select_top_columns(table, top_n=top_n)

    ylabel = groupby
    if table.empty or table.shape[1] == 0:
        return _draw_empty(ax, "RFU heatmap", ylabel)

    return _heatmap(
        table,
        ax=ax,
        title="RFU heatmap",
        xlabel="RFU",
        ylabel=groupby,
        colorbar_label="Proportion" if normalize else "Count",
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
        colorbar=colorbar,
        cax=cax,
    )


def rfu_score_hist(adata: Any, bins: int = 50, ax: Axes | None = None) -> Axes:
    """
    Plot a histogram of non-missing RFU scores.
    """
    if not hasattr(adata, "obs"):
        raise ValueError("AnnData-like object must have an .obs attribute.")
    if "rfu_score" not in adata.obs.columns:
        raise ValueError("adata.obs is missing required columns: ['rfu_score']")

    ax = _get_ax(ax)
    scores = pd.to_numeric(adata.obs["rfu_score"], errors="coerce").dropna()
    if scores.empty:
        ax.set_title("RFU score distribution")
        ax.set_xlabel("RFU score")
        ax.set_ylabel("Count")
        ax.text(
            0.5, 0.5, "No RFU scores available", transform=ax.transAxes, ha="center", va="center"
        )
        return ax

    ax.hist(scores.to_numpy(), bins=bins)
    ax.set_title("RFU score distribution")
    ax.set_xlabel("RFU score")
    ax.set_ylabel("Count")
    return ax


def rfu_metric_heatmap(
    data: RFUPseudobulkResult | pd.DataFrame,
    *,
    top_n: int | None = 50,
    row_standardize: bool = False,
    value_label: str | None = None,
    ax: Axes | None = None,
    cmap: Any = None,
    norm: Any = None,
    vmin: float | None = None,
    vmax: float | None = None,
    colorbar: bool = True,
    cax: Axes | None = None,
) -> Axes:
    """Plot RFUs by samples from a pseudobulk result or sample-by-RFU matrix.

    The DataFrame route can also display already prepared numeric summaries:
    name its index/columns and set value_label to the actual observation/metric
    units. Values are drawn transposed; top_n=None preserves all columns and
    their order. This route does not calculate or reinterpret estimands.

    Missing entries stay masked, including during row standardization. Observed
    constant rows retain the historical zero z-score convention. A copied norm
    or vmin/vmax supports shared scales; cmap accepts a name or colormap object.
    colorbar=False suppresses the bar; cax composes it on separate same-figure
    Axes. Defaults scale displayed values; return the supplied/new plot Axes.
    """
    matrix = data.matrix.copy() if isinstance(data, RFUPseudobulkResult) else data.copy()
    if matrix.empty or matrix.shape[1] == 0:
        raise ValueError("RFU metric heatmap input is empty.")
    matrix = matrix.apply(pd.to_numeric, errors="raise")
    if top_n is not None:
        if top_n < 1:
            raise ValueError("top_n must be positive or None.")
        totals = matrix.abs().sum(axis=0)
        selected = sorted(matrix.columns, key=lambda item: (-totals[item], str(item)))[:top_n]
        matrix = matrix.loc[:, selected]
    table = matrix.T
    if row_standardize:
        means = table.mean(axis=1)
        deviations = table.std(axis=1, ddof=0).replace(0, np.nan)
        observed = table.notna()
        table = table.sub(means, axis=0).div(deviations, axis=0).fillna(0.0).where(observed)
    return _heatmap(
        table,
        ax=_get_ax(ax),
        title="RFU metric heatmap",
        xlabel=str(matrix.index.name or "sample"),
        ylabel=str(matrix.columns.name or "RFU"),
        colorbar_label=value_label or ("Row z-score" if row_standardize else "Value"),
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
        colorbar=colorbar,
        cax=cax,
    )


def rfu_overlap_heatmap(
    data: RFUOverlapResult | pd.DataFrame,
    *,
    metric: str | None = None,
    direction: str | None = None,
    ax: Axes | None = None,
    cmap: Any = None,
    norm: Any = None,
    vmin: float | None = None,
    vmax: float | None = None,
    colorbar: bool = True,
    cax: Axes | None = None,
) -> Axes:
    """Plot a square RFU overlap matrix with explicit similarity/distance labeling.

    cmap, a copied norm or vmin/vmax, colorbar and same-figure cax follow
    rfu_metric_heatmap. Return the plot Axes; values are not recalculated.
    """
    if isinstance(data, RFUOverlapResult):
        matrix = data.matrix.copy()
        metric = data.metric
        direction = data.direction
    else:
        matrix = data.copy()
    if matrix.empty:
        raise ValueError("RFU overlap heatmap input is empty.")
    if matrix.shape[0] != matrix.shape[1]:
        raise ValueError("RFU overlap heatmap requires a square matrix.")
    if matrix.index.astype(str).tolist() != matrix.columns.astype(str).tolist():
        raise ValueError("RFU overlap heatmap row and column sample labels must match in order.")
    direction = direction or "similarity"
    return _heatmap(
        matrix,
        ax=_get_ax(ax),
        title=f"RFU overlap: {metric or 'metric'} ({direction})",
        xlabel="Sample",
        ylabel="Sample",
        colorbar_label=direction.title(),
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
        colorbar=colorbar,
        cax=cax,
    )


def rfu_convergence(
    metrics: pd.DataFrame,
    *,
    richness_col: str = "unique_cdr3_richness",
    abundance_col: str = "cell_abundance",
    rfu_col: str = "rfu_label",
    phenotype_col: str | None = None,
    annotate_top: int = 0,
    ax: Axes | None = None,
) -> Axes:
    """Plot RFU sequence richness against abundance or multiplicity."""
    required = [richness_col, abundance_col, rfu_col]
    if phenotype_col is not None:
        required.append(phenotype_col)
    missing = [column for column in required if column not in metrics]
    if missing:
        raise ValueError(f"RFU convergence input is missing columns: {missing}")
    if metrics.empty:
        raise ValueError("RFU convergence input is empty.")
    plot_ax = _get_ax(ax)
    if phenotype_col is None:
        plot_ax.scatter(metrics[richness_col], metrics[abundance_col])
    else:
        for phenotype in sorted(metrics[phenotype_col].dropna().unique(), key=str):
            subset = metrics.loc[metrics[phenotype_col].eq(phenotype)]
            plot_ax.scatter(subset[richness_col], subset[abundance_col], label=str(phenotype))
        plot_ax.legend(title=phenotype_col, frameon=False)
    if annotate_top:
        if annotate_top < 0:
            raise ValueError("annotate_top must be non-negative.")
        ranked = metrics.assign(_order=range(len(metrics))).sort_values(
            [abundance_col, richness_col, "_order"], ascending=[False, False, True], kind="stable"
        )
        for _, row in ranked.head(annotate_top).iterrows():
            plot_ax.annotate(str(row[rfu_col]), (row[richness_col], row[abundance_col]))
    plot_ax.set_xlabel(richness_col)
    plot_ax.set_ylabel(abundance_col)
    plot_ax.set_title("RFU convergence")
    return plot_ax


def rfu_phenotype_heatmap(
    coupling: pd.DataFrame,
    *,
    rfu_col: str = "rfu_label",
    phenotype_col: str = "phenotype",
    value_col: str = "phenotype_specific_proportion",
    top_n: int | None = 50,
    min_prevalence: float = 0.0,
    ax: Axes | None = None,
    cmap: Any = None,
    norm: Any = None,
    vmin: float | None = None,
    vmax: float | None = None,
    colorbar: bool = True,
    cax: Axes | None = None,
) -> Axes:
    """Plot RFU-by-phenotype coupling values from the long-form result table.

    Absent or null combinations remain masked, not zero. Supply explicit zero
    rows when the preparation establishes observed zero support. The historical
    prevalence filter still counts positive values over all displayed phenotypes.
    cmap, a copied norm or vmin/vmax, colorbar and same-figure cax follow
    rfu_metric_heatmap. Return the plot Axes.
    """
    required = [rfu_col, phenotype_col, value_col]
    missing = [column for column in required if column not in coupling]
    if missing:
        raise ValueError(f"RFU phenotype heatmap input is missing columns: {missing}")
    if coupling.empty:
        raise ValueError("RFU phenotype heatmap input is empty.")
    table = coupling.pivot(index=rfu_col, columns=phenotype_col, values=value_col)
    prevalence = (table > 0).fillna(False).mean(axis=1)
    table = table.loc[prevalence >= min_prevalence]
    if top_n is not None:
        if top_n < 1:
            raise ValueError("top_n must be positive or None.")
        totals = table.abs().sum(axis=1)
        selected = sorted(table.index, key=lambda item: (-totals[item], str(item)))[:top_n]
        table = table.loc[selected]
    if table.empty:
        raise ValueError("No RFUs remain after phenotype heatmap filtering.")
    return _heatmap(
        table,
        ax=_get_ax(ax),
        title="RFU phenotype coupling",
        xlabel=phenotype_col,
        ylabel="RFU",
        colorbar_label=value_col,
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
        colorbar=colorbar,
        cax=cax,
    )


def repertoire_metric_comparison(
    repertoire: pd.DataFrame,
    rfu: pd.DataFrame,
    *,
    sample_key: str,
    repertoire_metric: str,
    rfu_metric: str,
    ax: Axes | None = None,
) -> Axes:
    """Scatter two descriptive sample-level metrics without inferential claims."""
    for name, table, metric_name in (
        ("repertoire", repertoire, repertoire_metric),
        ("RFU", rfu, rfu_metric),
    ):
        missing = [column for column in (sample_key, metric_name) if column not in table]
        if missing:
            raise ValueError(f"{name} metric input is missing columns: {missing}")
    merged = repertoire[[sample_key, repertoire_metric]].merge(
        rfu[[sample_key, rfu_metric]], on=sample_key, how="inner", validate="one_to_one"
    )
    if merged.empty:
        raise ValueError("Repertoire comparison has no matched samples.")
    plot_ax = _get_ax(ax)
    plot_ax.scatter(merged[repertoire_metric], merged[rfu_metric])
    for _, row in merged.iterrows():
        plot_ax.annotate(str(row[sample_key]), (row[repertoire_metric], row[rfu_metric]))
    plot_ax.set_xlabel(repertoire_metric)
    plot_ax.set_ylabel(rfu_metric)
    plot_ax.set_title("RFU and conventional repertoire metrics")
    return plot_ax


def _antigen_abundance_table(
    abundance: pd.DataFrame,
    *,
    rfu_col: str,
    antigen_col: str,
    value_col: str,
    top_n_rfus: int | None,
    top_n_antigens: int | None,
) -> pd.DataFrame:
    if abundance.empty:
        raise ValueError("RFU-antigen plot input is empty.")
    required = [rfu_col, antigen_col, value_col]
    missing = [column for column in required if column not in abundance]
    if missing:
        raise ValueError(f"RFU-antigen input is missing columns: {missing}")
    data = abundance.loc[
        abundance[rfu_col].notna() & abundance[antigen_col].notna(), required
    ].copy()
    if data.empty:
        raise ValueError("RFU-antigen plot input is empty.")
    data[value_col] = pd.to_numeric(data[value_col], errors="raise")
    totals = data.groupby(rfu_col, observed=True)[value_col].sum()
    antigens = data.groupby(antigen_col, observed=True)[value_col].sum()
    ordered_rfus = sorted(totals.index, key=lambda item: (-totals[item], str(item)))
    ordered_antigens = sorted(antigens.index, key=lambda item: (-antigens[item], str(item)))
    if top_n_rfus is not None:
        if top_n_rfus < 1:
            raise ValueError("top_n_rfus must be positive or None.")
        ordered_rfus = ordered_rfus[:top_n_rfus]
    if top_n_antigens is not None:
        if top_n_antigens < 1:
            raise ValueError("top_n_antigens must be positive or None.")
        ordered_antigens = ordered_antigens[:top_n_antigens]
    table = data.pivot_table(
        index=rfu_col,
        columns=antigen_col,
        values=value_col,
        aggfunc="sum",
        fill_value=0.0,
    )
    return table.reindex(index=ordered_rfus, columns=ordered_antigens, fill_value=0.0)


def rfu_antigen_heatmap(
    abundance: pd.DataFrame,
    *,
    rfu_col: str = "rfu_label",
    antigen_col: str = "epitope",
    value_col: str = "within_rfu_proportion",
    top_n_rfus: int | None = 30,
    top_n_antigens: int | None = 30,
    ax: Axes | None = None,
) -> Axes:
    """Plot deterministic RFU-by-antigen evidence abundance or proportion."""
    table = _antigen_abundance_table(
        abundance,
        rfu_col=rfu_col,
        antigen_col=antigen_col,
        value_col=value_col,
        top_n_rfus=top_n_rfus,
        top_n_antigens=top_n_antigens,
    )
    return _heatmap(
        table,
        ax=_get_ax(ax),
        title="RFU antigen evidence",
        xlabel=antigen_col,
        ylabel=rfu_col,
        colorbar_label=value_col,
    )


def rfu_antigen_coherence(
    metrics: pd.DataFrame,
    *,
    x: str = "vdjdb_matched_sequences",
    y: str = "antigen_purity",
    size: str = "total_rfu_sequences",
    color: str | None = None,
    ax: Axes | None = None,
) -> Axes:
    """Plot descriptive RFU antigen-evidence coherence without inferential claims."""
    required = [x, y, size, *([color] if color else [])]
    missing = [column for column in required if column not in metrics]
    if missing:
        raise ValueError(f"RFU antigen-coherence input is missing columns: {missing}")
    data = metrics.dropna(subset=[x, y, size]).copy()
    if data.empty:
        raise ValueError("RFU antigen-coherence plot has no finite rows.")
    x_values = pd.to_numeric(data[x], errors="raise")
    y_values = pd.to_numeric(data[y], errors="raise")
    sizes = pd.to_numeric(data[size], errors="raise").clip(lower=0)
    scaled_sizes = 25.0 + 125.0 * sizes / max(float(sizes.max()), 1.0)
    plot_ax = _get_ax(ax)
    if color is None:
        plot_ax.scatter(x_values, y_values, s=scaled_sizes, alpha=0.75)
    else:
        categorical = pd.Categorical(data[color].astype("string"))
        points = plot_ax.scatter(
            x_values,
            y_values,
            s=scaled_sizes,
            c=categorical.codes,
            alpha=0.75,
        )
        labels = [str(label) for label in categorical.categories]
        handles, _ = points.legend_elements()
        plot_ax.legend(handles, labels, title=color, frameon=False)
    plot_ax.set_xlabel(x)
    plot_ax.set_ylabel(y)
    plot_ax.set_title("RFU antigen-evidence coherence")
    return plot_ax


def antigen_permutation_distribution(
    result: AntigenPermutationResult,
    *,
    bins: int = 30,
    ax: Axes | None = None,
) -> Axes:
    """Plot an observed coherence statistic against its permutation null."""
    if not isinstance(result, AntigenPermutationResult):
        raise TypeError("result must be an AntigenPermutationResult.")
    values = np.asarray(result.permutation_values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        raise ValueError("Permutation result contains no finite null values.")
    if bins < 1:
        raise ValueError("bins must be positive.")
    plot_ax = _get_ax(ax)
    plot_ax.hist(values, bins=bins, alpha=0.7, label="Permutation null")
    plot_ax.axvline(result.observed, color="black", linestyle="--", label="Observed")
    plot_ax.set_xlabel(str(result.parameters.get("metric", "coherence statistic")))
    plot_ax.set_ylabel("Permutation count")
    plot_ax.set_title("RFU antigen-coherence null benchmark")
    plot_ax.legend(frameon=False)
    return plot_ax


def rfu_antigen_bubble(
    abundance: pd.DataFrame,
    *,
    rfu_col: str = "rfu_label",
    antigen_col: str = "epitope",
    size_col: str = "antigen_abundance",
    color_col: str = "within_rfu_proportion",
    top_n_rfus: int | None = 30,
    top_n_antigens: int | None = 30,
    ax: Axes | None = None,
) -> Axes:
    """Plot RFU-antigen evidence with abundance size and within-RFU proportion color."""
    size_table = _antigen_abundance_table(
        abundance,
        rfu_col=rfu_col,
        antigen_col=antigen_col,
        value_col=size_col,
        top_n_rfus=top_n_rfus,
        top_n_antigens=top_n_antigens,
    )
    color_table = _antigen_abundance_table(
        abundance,
        rfu_col=rfu_col,
        antigen_col=antigen_col,
        value_col=color_col,
        top_n_rfus=None,
        top_n_antigens=None,
    ).reindex(index=size_table.index, columns=size_table.columns, fill_value=0.0)
    sizes = size_table.to_numpy(dtype=float)
    scaled = 20.0 + 180.0 * sizes / max(float(sizes.max()), 1.0)
    y_positions, x_positions = np.indices(size_table.shape)
    plot_ax = _get_ax(ax)
    points = plot_ax.scatter(
        x_positions.ravel(),
        y_positions.ravel(),
        s=scaled.ravel(),
        c=color_table.to_numpy(dtype=float).ravel(),
    )
    plot_ax.set_xticks(np.arange(size_table.shape[1]))
    plot_ax.set_xticklabels(size_table.columns.astype(str), rotation=90)
    plot_ax.set_yticks(np.arange(size_table.shape[0]))
    plot_ax.set_yticklabels(size_table.index.astype(str))
    plot_ax.set_xlabel(antigen_col)
    plot_ax.set_ylabel(rfu_col)
    plot_ax.set_title("RFU antigen evidence")
    plot_ax.figure.colorbar(points, ax=plot_ax, label=color_col)
    return plot_ax


__all__ = [
    "regulatory_locus",
    "regulatory_overlap",
    "regulatory_network",
    "rfu_state_comparison",
    "rfu_umap",
    "rfu_vj_usage",
    "rfu_cdr3_spectratype",
    "rfu_membership_network",
    "rfu_longitudinal_presence",
    "regulatory_evidence_heatmap",
    "regulatory_evidence_bar",
    "antigen_permutation_distribution",
    "repertoire_metric_comparison",
    "rfu_antigen_bubble",
    "rfu_antigen_coherence",
    "rfu_antigen_heatmap",
    "rfu_bar",
    "rfu_convergence",
    "rfu_heatmap",
    "rfu_metric_heatmap",
    "rfu_overlap_heatmap",
    "rfu_phenotype_heatmap",
    "rfu_score_hist",
]


def _regulatory_matrix(result: RegulatoryTriangulationResult) -> pd.DataFrame:
    columns = {
        "has_rfu_qtl": "rfuQTL",
        "has_caqtl": "caQTL",
        "has_eqtl": "eQTL",
        "has_gwas": "GWAS",
    }
    matrix = result.rfu_summary.set_index("rfu_label")[list(columns)].rename(columns=columns)
    matrix["High PIP (eQTL/caQTL)"] = (
        result.rfu_summary.set_index("rfu_label")["eqtl_finemapped"]
        | result.rfu_summary.set_index("rfu_label")["caqtl_finemapped"]
    )
    return matrix.astype(int)


def regulatory_evidence_heatmap(
    result: RegulatoryTriangulationResult,
    *,
    ax: Axes | None = None,
    cmap: Any = None,
    norm: Any = None,
    vmin: float | None = None,
    vmax: float | None = None,
    colorbar: bool = True,
    cax: Axes | None = None,
) -> Axes:
    """Plot RFUs × observed evidence types; RFU-level unions may span variants.

    cmap, a copied norm or vmin/vmax, colorbar and same-figure cax follow
    rfu_metric_heatmap. Explicit vmin=0, vmax=1 shares binary scales across
    panels. Zero means no observed support in supplied evidence, not a negative
    association test. Return the plot Axes.
    """
    ax = _get_ax(ax)
    matrix = _regulatory_matrix(result)
    if matrix.empty:
        return _draw_empty(ax, "Regulatory evidence", "RFU")
    return _heatmap(
        matrix,
        ax=ax,
        title="Observed regulatory evidence (RFU unions)",
        xlabel="Evidence type",
        ylabel="RFU",
        colorbar_label="Observed (0/1)",
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
        colorbar=colorbar,
        cax=cax,
    )


def regulatory_evidence_bar(
    result: RegulatoryTriangulationResult,
    *,
    ax: Axes | None = None,
) -> Axes:
    """Count RFUs with each supplied evidence type; categories can overlap."""
    ax = _get_ax(ax)
    counts = _regulatory_matrix(result).sum(axis=0)
    ax.bar(counts.index, counts.to_numpy())
    ax.set_ylabel("RFUs with observed evidence")
    ax.set_title("Regulatory evidence coverage")
    ax.tick_params(axis="x", rotation=45)
    return ax


def regulatory_locus(
    result: RegulatoryLocusResult,
    *,
    track: str | None = None,
    ax: Axes | None = None,
    highlight_shared: bool = True,
    color: Any = "#0072B2",
    shared_color: Any = "#D55E00",
    size: float = 24,
    legend: bool = True,
    rasterized: bool = False,
    title: str | None = None,
    ylabel: str | None = None,
    ylim: tuple[float, float] | None = None,
    variant_guides: Sequence[str] | None = None,
) -> Axes:
    """Draw one prepared genomic track and return its Matplotlib Axes.

    Choose track from result.tracks.track_id; automatic selection requires
    exactly one track with selected records. Compose aligned panels by passing
    separate Axes for each track. Coordinates share the prepared interval.
    Default ticks show whole base positions with spacing based on panel width.
    With sharex=True, only panels with visible tick labels get an x caption.
    Caller-supplied tick locations and labels take precedence.
    Heterogeneous effects retain separate original scales. No effect alignment,
    significance threshold, LD, recombination map or credible set is computed.

    Orange points mark exact ordered variants shared between selected RFU and
    external records, not colocalization. An upward triangle marks a raw zero
    p-value plotted at the caller's explicit floor. Missing/excluded measures
    remain in the preparation result. Sharing means an ordered key occurs in
    selected RFU records and at least one selected external layer; it does not
    require both eQTL and caQTL or imply statistical significance.

    ylim explicitly sets a finite increasing display range. Reuse it only for
    comparable measures; heterogeneous effects are never aligned automatically.
    variant_guides lists unique exact keys present anywhere in the prepared
    locus. Neutral vertical lines mark their positions on every requested track,
    even if that track lacks the key. Guides do not assert sharing or LD; distinct
    alleles at the same position share one line. Defaults leave both disabled.
    No automatic save/show, source mutation or global settings.
    """
    if not isinstance(result, RegulatoryLocusResult):
        raise TypeError("regulatory_locus requires a prepared RegulatoryLocusResult")
    if track is None:
        populated = result.tracks.loc[result.tracks.selected_records.gt(0)]
        if len(populated) != 1:
            raise ValueError(
                "Select one explicit track_id; compose different outcomes on separate Axes"
            )
        track = populated.track_id.iloc[0]
    selected = result.tracks.loc[result.tracks.track_id.eq(track)]
    if len(selected) != 1:
        raise ValueError("track must identify exactly one prepared track_id")
    if not np.isfinite(size) or size <= 0:
        raise ValueError("size must be positive and finite")
    limits = None
    if ylim is not None:
        try:
            limits = np.asarray(ylim, dtype=float)
        except (ValueError, TypeError) as exc:
            raise ValueError("ylim requires two finite increasing numeric limits") from exc
        if limits.shape != (2,) or not np.isfinite(limits).all() or limits[0] >= limits[1]:
            raise ValueError("ylim requires two finite increasing numeric limits")
    guide_positions = []
    if variant_guides is not None:
        if isinstance(variant_guides, (str, bytes)):
            raise ValueError("variant_guides requires a sequence of unique prepared variant keys")
        guides = list(variant_guides)
        if any(not isinstance(key, str) for key in guides) or len(set(guides)) != len(guides):
            raise ValueError("variant_guides requires a sequence of unique prepared variant keys")
        unknown = set(guides) - set(result.points.variant_key.dropna())
        if unknown:
            raise ValueError(
                f"variant_guides keys are absent from the prepared locus: {sorted(unknown)}"
            )
        guide_positions = sorted(
            set(result.points.loc[result.points.variant_key.isin(guides), "position"])
        )
    ax = _get_ax(ax, layout="constrained")
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    for position in guide_positions:
        ax.axvline(
            position, color="#999999", linestyle=":", linewidth=0.8, zorder=0, label="_nolegend_"
        )

    info = selected.iloc[0]
    points = result.points.loc[
        result.points.track_id.eq(track) & result.points.plot_status.eq("plotted")
    ]
    labels = {"rfu_qtl": "RFU-QTL", "eqtl": "eQTL", "caqtl": "caQTL", "gwas": "GWAS"}
    for shared in (False, True) if highlight_shared else (False,):
        group = points.loc[points.shared_exact.eq(shared)] if highlight_shared else points
        for censored in (False, True):
            subset = group.loc[group.zero_p_censored.eq(censored)]
            if subset.empty:
                continue
            label = "Exact RFU–external match" if shared else "Supplied record"
            if censored:
                label += " (zero p at display floor)"
            ax.scatter(
                subset.position.to_numpy(dtype=float),
                subset.plot_value.to_numpy(dtype=float),
                s=size,
                color=shared_color if shared else color,
                marker="^" if censored else "o",
                label=label,
                rasterized=rasterized,
            )
    if points.empty:
        message = (
            "Layer unsupplied or unavailable"
            if info.status == "unsupplied_or_unavailable"
            else "No plotted records in selected input"
        )
        ax.text(0.5, 0.5, message, transform=ax.transAxes, ha="center", va="center")
        ax.set_yticks([])
    if legend and len(points):
        ax.legend(frameon=False, fontsize="small")
    default_label = {
        "neg_log10_pvalue": "−log₁₀(supplied p)",
        "supplied_neg_log10_pvalue": "Supplied −log₁₀(p)",
        "beta": "Effect estimate (source outcome scale)",
        "pip": "Supplied PIP",
        "odds_ratio": "Supplied odds ratio",
    }[info.measure]
    ax.set_ylabel(default_label if ylabel is None else ylabel)
    default_title = " | ".join(
        str(value)
        for value in (labels[info.layer], info.target, info.source, info.context)
        if pd.notna(value)
    )
    ax.set_title(default_title if title is None else title)
    p = result.provenance
    left, right = p["start"], p["end"]
    ax.set_xlim((left - 0.5, right + 0.5) if left == right else (left, right))
    if ax.xaxis.isDefault_majloc:
        # Matplotlib estimates tick space for labels about four digits wide.
        # Allow for full, comma-separated positions and a small gap.
        columns = len(f"{right:,}") + 2
        bins = max(2, min(8, 4 * ax.xaxis.get_tick_space() // columns))
        minimum = 1 if left == right else 2
        ax.xaxis.set_major_locator(MaxNLocator(nbins=bins, integer=True, min_n_ticks=minimum))
    if ax.xaxis.isDefault_majfmt:
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, _: f"{int(x):,}" if float(x).is_integer() else f"{x:,}")
        )
    if ax.get_xticklabels() and not ax.get_xlabel():
        ax.set_xlabel(f"{p['genome_build']} chromosome {p['chromosome']} position (bp)")
    if limits is not None:
        ax.set_ylim(*limits)
    elif info.measure == "pip":
        ax.set_ylim(0, 1)
    return ax


def _overlap_comparison(ax, prepared, colors, normalize):
    """Align the three unit tables by metric, leaving RFU-only gaps explicit."""
    counts = prepared.counts
    levels = ("variant", "variant_rfu", "rfu")
    # The RFU view contains the complete ordered set of categories.
    labels = counts.loc[counts.level.eq("rfu"), ["metric", "label"]]
    rows = {(row.level, row.metric): row for row in counts.itertuples(index=False)}
    limit = 1 if normalize else max(1, int(counts.denominator.max()))
    width = 0.76
    for y, metric in enumerate(labels.metric):
        for x, level in enumerate(levels):
            if metric == "different_variants_only" and level != "rfu":
                ax.text(x, y, "N/A", ha="center", va="center", color="#606B78", fontsize="small")
                continue
            row = rows[level, metric]
            if pd.isna(row.n):
                text = "Unsupplied" if row.status == "unsupplied_layer" else "Unknown"
            elif normalize and pd.isna(row.fraction):
                text = f"Undefined ({row.n}/0)"
            else:
                value = row.fraction if normalize else row.n
                ax.hlines(y + 0.21, x - width / 2, x + width / 2, color="#E4E9EE", linewidth=3)
                ax.barh(
                    y + 0.21,
                    width * value / limit,
                    left=x - width / 2,
                    height=0.1,
                    color=colors.get(metric, "#0072B2"),
                    zorder=3,
                )
                ax.text(x, y - 0.08, f"{row.n:,} / {row.denominator:,}", ha="center", va="center")
                continue
            ax.text(x, y, text, ha="center", va="center", color="#606B78", fontsize="small")
    ax.set_xticks(range(3), ["Variants", "Variant–RFU pairs", "RFUs"], weight="bold")
    ax.set_yticks(range(len(labels)), labels.label)
    ax.xaxis.tick_top()
    ax.tick_params(axis="both", length=0, pad=7)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.spines[:].set_visible(False)
    return (
        "Bar length shows the fraction of each unit’s denominator"
        if normalize
        else f"Bar length shows count from 0 to {limit:,}"
    )


def regulatory_overlap(
    summary: RegulatoryOverlapSummary | RegulatoryOverlapPlot,
    *,
    level: str | None = None,
    view: str | None = None,
    normalize: bool = False,
    ax: Axes | None = None,
    palette: Mapping[str, Any] | None = None,
) -> Axes:
    """Plot exclusive intersections or explicitly overlapping evidence marginals.

    Accept a Phase I RegulatoryOverlapSummary or prepared RegulatoryOverlapPlot.
    For a summary, omitted level/view mean variant/exclusive; for a prepared
    object they retain its declared choices. Supported units are variant,
    variant_rfu, rfu and all. Use level="all" for aligned columns on one Axes.
    Each cell reports count / full denominator. Bars share a count scale by
    default, or span 0 to 1 with normalize=True. N/A marks a category defined
    only for RFUs. Views are exclusive, marginal, high_pip or conditional.
    RFU exclusive categories split same-variant from different-variant unions.
    Normalization uses the complete unit denominator; unknown/zero-denominator
    fractions are never replaced with zero. No counts are recomputed from cells.
    Return the supplied/new Axes; no automatic save/show or source mutation.
    """
    if isinstance(summary, RegulatoryOverlapPlot):
        prepared = summary
        if (level is not None and level != prepared.provenance["level"]) or (
            view is not None and view != prepared.provenance["view"]
        ):
            raise ValueError("level/view conflict with the prepared overlap display")
    else:
        prepared = prepare_regulatory_overlap_plot(
            summary,
            level="variant" if level is None else level,
            view="exclusive" if view is None else view,
        )
    if not isinstance(normalize, bool):
        raise ValueError("normalize must be Boolean")
    colors = {
        "eqtl_only": "#0072B2",
        "caqtl_only": "#E69F00",
        "same_variant_eqtl_caqtl": "#009E73",
        "different_variants_only": "#CC79A7",
        "neither_eqtl_caqtl": "#999999",
    }
    if palette is not None:
        if set(palette) - set(prepared.counts.metric):
            raise ValueError("Palette keys must be metrics in this prepared view")
        colors.update(palette)
    ax = _get_ax(ax, figsize=(7.6, 4.6), layout="constrained")
    p, original = prepared.provenance, prepared.provenance["summary"]
    kind = {
        "exclusive": "Exclusive eQTL/caQTL intersections",
        "marginal": "Observed marginals (overlap)",
        "high_pip": f"Supplied PIP ≥ {original['pip_threshold']:g} (overlap)",
        "conditional": f"Conditional: {original['conditional_col']} (overlap)",
    }[p["view"]]
    policy = "Exact + reversed matches" if original["include_reversed"] else "Exact ordered matches"
    unsupplied = (
        ", ".join(layer for layer, supplied in original["layer_supplied"].items() if not supplied)
        or "none"
    )
    evidence = (
        f"{policy}: {original['included_exact_pairs']} exact / {original['included_reversed_pairs']} reversed pairs\n"
        f"Unresolved RFU-QTL records: {original['unresolved_rfu_records']}; unsupplied: {unsupplied}"
    )
    if p["level"] == "all":
        scale = _overlap_comparison(ax, prepared, colors, normalize)
        ax.set_title(kind, pad=12)
        ax.set_xlabel(
            f"{scale}\n{evidence}\nOnly the RFU denominator includes unresolved records",
            fontsize="small",
            labelpad=8,
        )
        return ax
    values = prepared.counts.fraction if normalize else prepared.counts.n
    maximum = 1.0 if normalize else max(1.0, float(values.max()) if values.notna().any() else 1.0)
    for y, row in enumerate(prepared.counts.itertuples(index=False)):
        value = row.fraction if normalize else row.n
        if pd.isna(row.n):
            label = (
                "Unknown: layer not supplied"
                if row.status == "unsupplied_layer"
                else "Unknown: conditional metadata"
            )
            x = 0
        elif pd.isna(value):
            label, x = f"Undefined ({int(row.n)} / {row.denominator})", 0
        else:
            ax.barh(y, float(value), color=colors.get(row.metric, "#0072B2"), height=0.65)
            label, x = f"{int(row.n)} / {row.denominator}", float(value)
        ax.text(x + maximum * 0.02, y, label, va="center", fontsize="small")
    ax.set_yticks(range(len(prepared.counts)), prepared.counts.label)
    ax.invert_yaxis()
    from matplotlib.ticker import MaxNLocator

    ax.set_xlim(0, maximum * 1.4)
    if ax.xaxis.isDefault_majloc:
        if normalize:
            ax.set_xticks(np.linspace(0, 1, 5))
        else:
            ax.xaxis.set_major_locator(MaxNLocator(integer=True, min_n_ticks=1, nbins=6))
    unit = {
        "variant": "Genomic variants",
        "variant_rfu": "Variant–RFU associations",
        "rfu": "Distinct RFUs",
    }[p["level"]]
    ax.set_title(f"{unit}\n{kind}")
    qualifier = (
        "RFU denominator retains unresolved records"
        if p["level"] == "rfu"
        else "Unresolved variants excluded from this denominator"
    )
    ax.set_xlabel(
        f"{'Fraction' if normalize else 'Count'}; full denominator = {p['denominator']}\n"
        f"{evidence}\n{qualifier}",
        fontsize="small",
    )
    return ax


def regulatory_network(
    result: RegulatoryNetworkResult,
    *,
    ax: Axes | None = None,
    palette: Mapping[str, Any] | None = None,
    node_size: float = 55,
    labels: bool = True,
    legend: bool = True,
    fontsize: float = 8,
    rasterized: bool = False,
    scope_labels: bool = False,
) -> Axes:
    """Draw the prepared, bounded variant-to-target association graph.

    Full nodes/edges remain in result.nodes/result.edges; only display tables
    are drawn. Constant node_size is area in points squared, not significance
    or abundance. Colors identify variant/RFU/gene/peak/trait namespaces.
    All edges are actual supplied associations; no gene-to-peak or mediation
    edges, sequence distances or causal arrows are created. Exact matches only.
    scope_labels=True explicitly labels genome build, RFU reference ID and
    source/release/context when labels are drawn. These describe identifier
    namespaces, not significance, validated function or qualification thresholds.
    False preserves the compact labels. No metadata is used to infer edges.
    Labels sit outside the markers in point units. For a dense display, use a
    taller Axes or reduce the selection during preparation. Edges of the same
    target type may share a line collection. Count records from display_edges.
    Return the supplied/new Axes. No automatic save/show or layout dependency.
    """
    if not isinstance(result, RegulatoryNetworkResult):
        raise TypeError("Expected prepared RegulatoryNetworkResult")
    if not isinstance(scope_labels, bool):
        raise ValueError("scope_labels must be Boolean")
    if not np.isfinite(node_size) or node_size <= 0 or not np.isfinite(fontsize) or fontsize <= 0:
        raise ValueError("node_size and fontsize must be positive and finite")
    colors = {
        "rfu": "#0072B2",
        "variant": "#666666",
        "gene": "#D55E00",
        "peak": "#009E73",
        "trait": "#CC79A7",
    }
    if palette is not None:
        if set(palette) - set(colors):
            raise ValueError("Palette keys must be rfu, variant, gene, peak or trait")
        colors.update(palette)
    ax = _get_ax(ax, layout="constrained")
    from matplotlib.collections import LineCollection

    nodes, edges = result.display_nodes, result.display_edges
    by_id = {node.node_id: node for node in nodes.itertuples(index=False)}
    # Keep a segment for each supplied record, including coincident endpoints.
    # Batch repeated links without building two Series and an artist per edge.
    by_kind: dict[str, list] = {}
    for source, target in zip(edges.source, edges.target, strict=True):
        left, right = by_id[source], by_id[target]
        by_kind.setdefault(right.kind, []).append(((left.x, left.y), (right.x, right.y)))
    for kind, segments in by_kind.items():
        style = dict(color=colors[kind], linewidth=0.8, alpha=0.65, zorder=1, rasterized=rasterized)
        if len(segments) == 1:
            ax.plot(*zip(*segments[0], strict=True), **style)
        else:
            ax.add_collection(LineCollection(segments, **style), autolim=False)
    for kind, color in colors.items():
        group = nodes.loc[nodes.kind.eq(kind)]
        if len(group):
            ax.scatter(
                group.x,
                group.y,
                s=node_size,
                color=color,
                label={
                    "rfu": "RFU",
                    "variant": "Variant",
                    "gene": "Gene",
                    "peak": "Peak",
                    "trait": "Trait",
                }[kind],
                zorder=2,
                rasterized=rasterized,
            )
    if labels:
        gap = np.sqrt(node_size) / 2 + 2.5
        for node in by_id.values():
            if node.kind == "variant":
                offset, align, label = (0, gap), "center", node.label
            elif node.kind == "rfu":
                offset, align, label = (-gap, 0), "right", node.label
            else:
                offset, align = (gap, 0), "left"
                metadata = " / ".join(
                    str(value) for value in (node.source, node.context) if pd.notna(value)
                )
                label = f"{node.label}\n{metadata}" if metadata else node.label
            if scope_labels:
                if node.kind == "variant":
                    label = f"{node.genome_build}\n{node.label}"
                elif node.kind == "rfu":
                    audit = result.provenance["reference_compatibility"]
                    reference = (
                        str(audit["observed_reference_identities"][0])
                        if audit["status"] == "verified"
                        else "unverified (not supplied)"
                    )
                    label = f"{node.label}\nreference ID: {reference}"
                else:
                    label = (
                        str(node.label)
                        + "\n"
                        + "\n".join(
                            f"{name}: {value}"
                            for name, value in (
                                ("source", node.source),
                                ("release", node.release),
                                ("context", node.context),
                            )
                            if pd.notna(value)
                        )
                    )
            ax.annotate(
                label,
                xy=(node.x, node.y),
                xytext=offset,
                textcoords="offset points",
                ha=align,
                va="bottom" if node.kind == "variant" else "center",
                fontsize=fontsize,
                parse_math=False,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 0.4},
            )
    if nodes.empty:
        ax.text(
            0.5,
            0.5,
            "No resolved associations in selected display",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
    if legend and len(nodes):
        ax.legend(
            frameon=False,
            fontsize=fontsize,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.01),
            ncols=5,
        )
    ax.set_xlim(
        (-1.2 if scope_labels else -0.6) if labels else -0.1,
        3.3 if labels and scope_labels else 3.1 if labels else 2.1,
    )
    ax.set_ylim((-0.04, 1.08) if labels and scope_labels else (0, 1.04))
    ax.set_axis_off()
    ax.set_title("Supplied variant-to-target associations (exact ordered matches)")
    return ax


def rfu_state_comparison(
    adata: Any,
    *,
    key: str = "scrfu_state_comparison",
    match: str = "eligible",
    metric: str = "top_share",
    labels: tuple[str, str] | None = None,
    ax: Axes | None = None,
    show: bool = False,
) -> Axes:
    """Plot paired state measurements. Coincident points scale with log2 count.

    Supply the annotated AnnData or the result of calling the analysis with
    inplace=False. Choose a support rule in counts.match. The diagonal denotes
    equal fractions. The default shows the fraction of cells in each
    RFU and state carrying its most frequent donor-specific TCRβ identity.
    With default fields an identity combines a person, the recorded CDR3
    nucleotide sequence and the TRBV and TRBJ calls. Maxima can differ by state.
    """
    from .state_comparison import _result

    result = _result(adata, key)
    titles = {
        "top_share": "Leading donor-specific identity share",
        "cell_fraction": "Cell fraction",
        "identity_fraction": "Identity-weighted state fraction",
        "donor_fraction": "Donor-weighted state fraction",
        "cell_fraction_without_top": "Cell fraction after leader removal",
    }
    if metric not in titles or match not in result.counts.match.values:
        raise ValueError("Unknown metric or support match.")
    if labels is not None and (
        not isinstance(labels, tuple)
        or len(labels) != 2
        or not all(isinstance(x, str) and x.strip() for x in labels)
    ):
        raise ValueError("Supply two nonempty display labels.")
    names = result.params["states"] if labels is None else labels
    q = result.pairs
    cols = ["first_" + metric, "second_" + metric]
    subset = q.loc[q[match], cols]
    valid = subset.dropna()
    points = valid.value_counts().rename("n").reset_index()
    plot_ax = _get_ax(ax, figsize=(5, 5), layout="constrained")
    plot_ax.plot([0, 1], [0, 1], lw=1, ls="--", color="#8193a5", zorder=0)
    if len(points):
        x, y = points[cols[0]], points[cols[1]]
        colors = np.where(y > x, "#08786e", np.where(x > y, "#b85426", "#68788d"))
        plot_ax.scatter(
            x,
            y,
            s=15 + 16 * np.log2(points.n),
            c=colors,
            alpha=0.78,
            linewidths=0.3,
            edgecolors="white",
        )
    else:
        plot_ax.text(
            0.5,
            0.5,
            "No eligible pairs with defined values",
            transform=plot_ax.transAxes,
            ha="center",
            bbox={"fc": "white", "ec": "none"},
        )
    plot_ax.set(xlim=(-0.035, 1.035), ylim=(-0.035, 1.035), aspect="equal")
    plot_ax.set_xlabel(str(names[0]), parse_math=False)
    plot_ax.set_ylabel(str(names[1]), parse_math=False)
    plot_ax.set_title(f"{titles[metric]}\n{len(valid):,} of {len(subset):,} eligible RFUs shown")
    if show:
        import matplotlib.pyplot as plt

        plt.show()
    return plot_ax
