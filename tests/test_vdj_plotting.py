"""Synthetic rendering contracts; no biological/private fixtures."""

from __future__ import annotations

import runpy
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.axes import Axes
from matplotlib.figure import Figure

import scrfu


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def _umap(rows, **kwargs):
    meta = rows.set_index("cell_id")
    xy = pd.DataFrame(np.arange(24).reshape(12, 2), index=meta.index)
    return scrfu.pl.rfu_umap(coordinates=xy, metadata=meta.iloc[::-1], **kwargs)


@pytest.mark.parametrize(
    "name",
    [
        "rfu_umap",
        "rfu_vj_usage",
        "rfu_cdr3_spectratype",
        "rfu_membership_network",
        "rfu_longitudinal_presence",
    ],
)
def test_public_import_and_axes_contract(name, vdj_rows, monkeypatch):
    assert name in scrfu.pl.__all__
    assert getattr(scrfu.pl, name).__doc__

    def forbidden(*args, **kwargs):
        pytest.fail("Plotting must not save or show automatically")

    monkeypatch.setattr(plt, "show", forbidden)
    monkeypatch.setattr(Figure, "savefig", forbidden)

    def draw(ax=None):
        if name == "rfu_umap":
            return _umap(vdj_rows, ax=ax)
        kwargs = {"ax": ax}
        if name == "rfu_longitudinal_presence":
            kwargs.update(
                sample_col="visit",
                sample_order=["before", "after"],
                donor_col="donor",
                donor="invented_donor_a",
            )
        return getattr(scrfu.pl, name)(vdj_rows, **kwargs)

    assert isinstance(draw(), Axes)
    fig, axes = plt.subplots(1, 2)
    assert draw(axes[1]) is axes[1]
    assert axes[1].figure is fig
    assert not axes[0].has_data()


def test_umap_keeps_coordinates_and_display_order(vdj_rows):
    ax = _umap(
        vdj_rows, display_cells=vdj_rows.cell_id.iloc[[8, 1, 4]].tolist(), highlight=["mock_rfu_A"]
    )
    np.testing.assert_array_equal(ax.collections[0].get_offsets(), [[2, 3], [8, 9], [16, 17]])
    np.testing.assert_array_equal(ax.collections[1].get_offsets(), [[2, 3]])
    full = scrfu.tl.prepare_rfu_membership(vdj_rows)
    assert full.rfus.abundance.sum() == 12


def test_umap_qualification_does_not_infer_threshold(vdj_rows):
    vdj_rows["eligible"] = True
    vdj_rows["pass_thr"] = vdj_rows.pass_thr.astype(object)
    vdj_rows.loc[0, "pass_thr"] = None
    vdj_rows.loc[1, "pass_thr"] = False
    ax = _umap(vdj_rows, qualification_col="pass_thr", eligible_col="eligible")
    assert {t.get_text() for t in ax.get_legend().texts} == {
        "Qualified",
        "Not qualified",
        "Missing qualification",
    }
    vdj_rows.loc[2, "eligible"] = False
    with pytest.raises(ValueError, match="ineligible"):
        _umap(vdj_rows, qualification_col="pass_thr", eligible_col="eligible")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"display_cells": ["absent"]},
        {"highlight": ["absent"]},
        {"palette": {}},
        {"color": "absent"},
        {"display_cells": []},
    ],
)
def test_umap_bad_display_arguments(vdj_rows, kwargs):
    with pytest.raises(ValueError):
        _umap(vdj_rows, **kwargs)


def test_vj_values_and_ribbons_keep_other_counts(vdj_rows):
    result = scrfu.tl.prepare_rfu_vj_usage(vdj_rows, groupby="rfu_label", top_n=1)
    ax = scrfu.pl.rfu_vj_usage(result, colorbar=False)
    values = np.asarray(ax.collections[0].get_array()).reshape(2, 2)
    np.testing.assert_allclose(values.sum(axis=1), 1)
    np.testing.assert_allclose(values[:, 1], [2 / 7, 1])
    ribbon = scrfu.pl.rfu_vj_usage(result, style="ribbon", group="mock_rfu_A")
    assert ribbon.get_ylim() == (0, 1)
    assert any(t.get_text() == "Other V" for t in ribbon.texts)
    assert result.denominators.sum() == 12


@pytest.mark.parametrize(
    "kwargs",
    [
        {"style": "invalid"},
        {"segment": "d"},
        {"style": "ribbon"},
        {"style": "ribbon", "group": "absent"},
    ],
)
def test_vj_invalid_modes(vdj_rows, kwargs):
    with pytest.raises(ValueError):
        scrfu.pl.rfu_vj_usage(vdj_rows, groupby="rfu_label", **kwargs)


def test_spectratype_artists_equal_prepared_bins(vdj_rows):
    result = scrfu.tl.prepare_rfu_cdr3_spectratype(vdj_rows, bins=[3.5, 4.5, 6.5])
    ax = scrfu.pl.rfu_cdr3_spectratype(result, normalize=False)
    np.testing.assert_array_equal(ax.patches[0].get_data().values, [5, 7])
    np.testing.assert_array_equal(ax.patches[0].get_data().edges, [3.5, 4.5, 6.5])


def test_network_edge_identity_layout_and_sizes(vdj_rows):
    result = scrfu.tl.prepare_rfu_membership(vdj_rows)
    ax = scrfu.pl.rfu_membership_network(result, size_scale=7, rfu_size=80)
    assert {x.get_gid() for x in ax.lines} == {
        f"{x.receptor_node}->{x.rfu_node}" for x in result.edges.itertuples()
    }
    for artist, row in zip(ax.collections, result.receptors.itertuples(), strict=False):
        assert artist.get_gid() == row.node_id
        assert artist.get_sizes()[0] == 7 * row.abundance
    second = scrfu.pl.rfu_membership_network(
        vdj_rows.sample(frac=1, random_state=1), size_scale=7, rfu_size=80
    )
    for a, b in zip(ax.collections, second.collections, strict=True):
        np.testing.assert_array_equal(a.get_offsets(), b.get_offsets())
    selected = scrfu.pl.rfu_membership_network(result, max_per_rfu=1, layout="radial")
    assert len(selected.lines) == 2
    assert result.rfus.abundance.sum() == 12


def test_network_explicit_positions_and_multiple_memberships(vdj_rows):
    result = scrfu.tl.prepare_rfu_membership(vdj_rows)
    ids = list(result.receptors.node_id) + list(result.rfus.node_id)
    pos = {key: np.asarray([i, -i], dtype=object) for i, key in enumerate(ids)}
    ax = scrfu.pl.rfu_membership_network(result, positions=pos)
    for artist in ax.collections:
        np.testing.assert_array_equal(artist.get_offsets(), [pos[artist.get_gid()]])
    chosen = result.receptors.node_id.iloc[[3, 0]].tolist()
    subset = scrfu.pl.rfu_membership_network(result, receptor_nodes=chosen, positions=pos)
    assert [a.get_gid() for a in subset.collections[:2]] == chosen
    assert len(subset.lines) == 2
    with pytest.raises(ValueError, match="positions"):
        scrfu.pl.rfu_membership_network(result, positions={})
    vdj_rows.loc[0, "rfu_label"] = "mock_rfu_B"
    result = scrfu.tl.prepare_rfu_membership(vdj_rows, allow_multiple_rfus=True)
    assert isinstance(scrfu.pl.rfu_membership_network(result), Axes)
    with pytest.raises(ValueError, match="unique membership"):
        scrfu.pl.rfu_membership_network(result, layout="radial")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"layout": "distance"},
        {"max_per_rfu": 0},
        {"receptor_nodes": ["absent"]},
        {"size_scale": -1},
        {"rfu_size": float("nan")},
        {"max_per_rfu": 1, "receptor_nodes": []},
    ],
)
def test_network_bad_display_options(vdj_rows, kwargs):
    with pytest.raises(ValueError):
        scrfu.pl.rfu_membership_network(vdj_rows, **kwargs)


def _long(rows, **kwargs):
    return scrfu.tl.prepare_rfu_longitudinal_presence(
        rows,
        sample_col="visit",
        sample_order=["after", "before"],
        donor_col="donor",
        identity_cols=["cdr3aa", "v_call"],
        **kwargs,
    )


def test_longitudinal_denominators_and_display_selection(vdj_rows):
    result = _long(vdj_rows)
    ax = scrfu.pl.rfu_longitudinal_presence(
        result,
        donor="invented_donor_a",
        measure="abundance",
        normalize=True,
        max_identities=1,
        colorbar=False,
    )
    np.testing.assert_allclose(
        np.asarray(ax.collections[0].get_array()).reshape(1, 2), [[1 / 3, 2 / 3]]
    )
    assert ax.get_xticklabels()[0].get_text() == "after (n=3)"
    alluvial = scrfu.pl.rfu_longitudinal_presence(
        result, donor="invented_donor_a", style="alluvial"
    )
    assert "n=4" in alluvial.get_ylabel()
    assert {x.get_text() for x in alluvial.get_legend().texts} == {
        "First only: 2",
        "Both: 1",
        "Last only: 1",
    }


def test_longitudinal_missing_visit_stays_missing(vdj_rows):
    rows = vdj_rows.loc[~(vdj_rows.donor.eq("invented_donor_a") & vdj_rows.visit.eq("after"))]
    result = _long(rows)
    ax = scrfu.pl.rfu_longitudinal_presence(result, donor="invented_donor_a", colorbar=False)
    assert np.ma.getmaskarray(ax.collections[0].get_array()).reshape(-1, 2)[:, 0].all()
    with pytest.raises(ValueError, match="missing visits"):
        scrfu.pl.rfu_longitudinal_presence(result, donor="invented_donor_a", style="alluvial")


@pytest.mark.parametrize(
    "kwargs",
    [
        {},
        {"donor": "unknown"},
        {"donor": "invented_donor_a", "normalize": True},
        {"donor": "invented_donor_a", "style": "alluvial", "max_identities": 1},
        {"donor": "invented_donor_a", "max_identities": 0},
    ],
)
def test_longitudinal_invalid_options(vdj_rows, kwargs):
    with pytest.raises(ValueError):
        scrfu.pl.rfu_longitudinal_presence(_long(vdj_rows), **kwargs)


def test_gallery_runs_from_scratch(tmp_path):
    module = runpy.run_path(str(Path(__file__).parents[1] / "examples" / "vdj_plotting.py"))
    module["render_gallery"](tmp_path)
    for suffix in ["svg", "png", "pdf"]:
        assert (tmp_path / f"synthetic_vdj_gallery.{suffix}").stat().st_size > 1000


@pytest.mark.parametrize(
    "preparer,plotter",
    [
        ("prepare_rfu_vj_usage", "rfu_vj_usage"),
        ("prepare_rfu_cdr3_spectratype", "rfu_cdr3_spectratype"),
        ("prepare_rfu_membership", "rfu_membership_network"),
    ],
)
def test_prepared_result_rejects_unit_relabeling(vdj_rows, preparer, plotter):
    result = getattr(scrfu.tl, preparer)(vdj_rows)
    with pytest.raises(ValueError, match="unit disagrees"):
        getattr(scrfu.pl, plotter)(result, unit="read")


def test_alluvial_zero_detection_and_unit_mismatch(vdj_rows):
    result = _long(vdj_rows, min_count=100)
    with pytest.raises(ValueError, match="No detected"):
        scrfu.pl.rfu_longitudinal_presence(result, donor="invented_donor_a", style="alluvial")
    with pytest.raises(ValueError, match="unit disagrees"):
        scrfu.pl.rfu_longitudinal_presence(result, unit="read")


@pytest.mark.parametrize("prepared", [False, True])
def test_longitudinal_plot_delegates_reference_validation(vdj_rows, prepared):
    vdj_rows["reference_identity"] = vdj_rows.visit.map(
        {"before": "reference_A", "after": "reference_B"}
    )
    data = scrfu.tl.prepare_receptor_plot_data(vdj_rows) if prepared else vdj_rows
    kwargs = dict(
        sample_col="visit",
        sample_order=["before", "after"],
        donor_col="donor",
        donor="invented_donor_a",
    )
    with pytest.raises(ValueError, match="incompatible reference identities"):
        scrfu.pl.rfu_longitudinal_presence(data, **kwargs)
    fig, ax = plt.subplots()
    assert (
        scrfu.pl.rfu_longitudinal_presence(
            data, identity_cols=["reference_identity", "rfu_label"], ax=ax, **kwargs
        )
        is ax
    )


@pytest.fixture
def panel_embedding():
    coordinates = pd.DataFrame(
        [[8, 1], [2, 6], [9, 5], [-1, -1], [4, 8], [0, 3]],
        index=["c3", "c1", "c6", "c2", "c5", "c4"],
    )
    meta = pd.DataFrame(
        {
            "rfu_label": ["Z", "A", "Z", None, "B", "B"],
            "saved_score": pd.array([-2, 0, 4, pd.NA, 1, np.nan], dtype="Float64"),
        },
        index=coordinates.index,
    )
    return scrfu.tl.prepare_rfu_embedding(coordinates=coordinates, metadata=meta.iloc[::-1])


def _facecolors(ax, layer=0):
    ax.figure.canvas.draw()
    return ax.collections[layer].get_facecolors()


@pytest.mark.parametrize("order", [None, ["unused", "Z", "B", "Missing", "A"]])
def test_umap_full_subset_highlight_rgba_and_legends(panel_embedding, order):
    data = panel_embedding
    full = scrfu.pl.rfu_umap(data, category_order=order)
    subset = scrfu.pl.rfu_umap(data, category_order=order, display_cells=["c4", "c2", "c5"])
    highlighted = scrfu.pl.rfu_umap(data, category_order=order, highlight=["B", "Z"])
    rgba = _facecolors(full)
    np.testing.assert_array_equal(_facecolors(subset), rgba[[3, 4, 5]])
    expected_order = ["B", "Z"] if order is None else ["Z", "B"]
    for layer, key in enumerate(expected_order, 1):
        positions = np.flatnonzero(data.metadata.rfu_label.eq(key))
        np.testing.assert_array_equal(
            highlighted.collections[layer].get_offsets(), data.coordinates[positions]
        )
        np.testing.assert_array_equal(_facecolors(highlighted, layer)[0], rgba[positions[0]])
    assert [t.get_text() for t in highlighted.get_legend().texts] == expected_order
    assert [t.get_text() for t in subset.get_legend().texts] == ["B", "Missing"]
    assert "unused" not in [t.get_text() for t in full.get_legend().texts]


def test_umap_explicit_palette_highlight_and_typed_ids(panel_embedding):
    from matplotlib.colors import to_rgba

    palette = {"B": "#CC79A7"}
    ax = scrfu.pl.rfu_umap(
        panel_embedding, highlight=["B"], palette=palette, labels={"B": "Group B"}
    )
    np.testing.assert_allclose(_facecolors(ax, 1)[0], to_rgba(palette["B"]))
    assert [t.get_text() for t in ax.get_legend().texts] == ["Group B"]
    data = panel_embedding
    data.metadata["rfu_label"] = pd.Series(
        [1, "1", 1, "1", 1, "1"], index=data.metadata.index, dtype=object
    )
    ax = scrfu.pl.rfu_umap(data, category_order=["1", 1], palette={1: "red", "1": "blue"})
    np.testing.assert_allclose(_facecolors(ax), [to_rgba(c) for c in ["red", "blue"] * 3])
    assert ax.collections[0].get_array() is None  # Numeric IDs never select continuous mode.
    sub = scrfu.pl.rfu_umap(data, display_cells=["c3", "c6"], category_order=["1", 1])
    assert len(sub.get_legend().texts) == 1


@pytest.mark.parametrize("order", [["A"], ["A", "A"], ["A", None], ["A", " "]])
def test_umap_invalid_category_schema(panel_embedding, order):
    with pytest.raises(ValueError):
        scrfu.pl.rfu_umap(panel_embedding, category_order=order)


def test_umap_missing_collision_and_ambiguous_typed_categories(panel_embedding):
    panel_embedding.metadata.loc["c3", "rfu_label"] = "Missing"
    with pytest.raises(ValueError, match="collides"):
        scrfu.pl.rfu_umap(panel_embedding, display_cells=["c1"])
    panel_embedding.metadata["rfu_label"] = pd.Series(
        [1, True, 1, True, 1, True], index=panel_embedding.metadata.index, dtype=object
    )
    with pytest.raises(ValueError, match="typed color identifiers"):
        scrfu.pl.rfu_umap(panel_embedding)


def test_umap_unused_schema_reserves_same_color_across_inputs(panel_embedding):
    other = scrfu.tl.prepare_rfu_embedding(
        coordinates=pd.DataFrame([[1, 2]], index=["other"]),
        metadata=pd.DataFrame({"rfu_label": ["B"]}, index=["other"]),
    )
    order = ["Z", "Missing", "unused", "A", "B"]
    full = scrfu.pl.rfu_umap(panel_embedding, category_order=order)
    ax = scrfu.pl.rfu_umap(other, category_order=order)
    np.testing.assert_array_equal(_facecolors(ax)[0], _facecolors(full)[4])
    assert [t.get_text() for t in ax.get_legend().texts] == ["B"]


def test_umap_continuous_full_input_scale_missing_and_order(panel_embedding):
    from matplotlib.colors import to_rgba

    full = scrfu.pl.rfu_umap(panel_embedding, color="saved_score", color_mode="continuous")
    subset = scrfu.pl.rfu_umap(
        panel_embedding,
        color="saved_score",
        color_mode="continuous",
        display_cells=["c4", "c5", "c1"],
        missing_color="#BBBBBB",
    )
    for ax in [full, subset]:
        assert (ax.collections[0].norm.vmin, ax.collections[0].norm.vmax) == (-2, 4)
    np.testing.assert_array_equal(full.collections[0].get_offsets(), panel_embedding.coordinates)
    np.testing.assert_array_equal(
        subset.collections[0].get_offsets(), panel_embedding.coordinates[[1, 4, 5]]
    )
    np.testing.assert_array_equal(full.collections[0].get_array().compressed(), [-2, 0, 4, 1])
    assert np.ma.getmaskarray(full.collections[0].get_array()).tolist() == [
        False,
        False,
        False,
        True,
        False,
        True,
    ]
    np.testing.assert_allclose(_facecolors(subset)[2], to_rgba("#BBBBBB"))
    np.testing.assert_allclose(_facecolors(subset)[:2], _facecolors(full)[[1, 4]])
    assert [t.get_text() for t in subset.get_legend().texts] == ["Missing score"]


def test_umap_continuous_shared_norm_cax_and_no_mutation(panel_embedding, monkeypatch):
    from matplotlib.colors import Normalize
    from pandas.testing import assert_frame_equal

    original = panel_embedding.metadata.copy(deep=True)
    coordinates = panel_embedding.coordinates.copy()
    settings = dict(matplotlib.rcParams)
    norm = Normalize(-5, 10)
    callbacks = dict(norm.callbacks.callbacks)
    cmap = matplotlib.colormaps["viridis"]
    bad = cmap.get_bad().copy()
    fig, (ax, cax) = plt.subplots(1, 2, gridspec_kw={"width_ratios": [12, 1]})

    def forbidden(*args, **kwargs):
        pytest.fail("Presentation must not save/show/assign/compute an embedding")

    monkeypatch.setattr(plt, "show", forbidden)
    monkeypatch.setattr(Figure, "savefig", forbidden)
    monkeypatch.setattr(scrfu.tl, "assign_rfu", forbidden)
    returned = scrfu.pl.rfu_umap(
        panel_embedding,
        color="saved_score",
        color_mode="continuous",
        norm=norm,
        cmap=cmap,
        ax=ax,
        cax=cax,
        colorbar_label="Saved score (arbitrary units)",
    )
    assert returned is ax and len(fig.axes) == 2
    assert cax.get_ylabel() == "Saved score (arbitrary units)"
    assert cax.collections[-1].get_rasterized() is False
    assert (norm.vmin, norm.vmax) == (-5, 10)
    assert norm.callbacks.callbacks == callbacks
    assert ax.collections[0].norm is not norm
    np.testing.assert_array_equal(cmap.get_bad(), bad)
    other = scrfu.tl.prepare_rfu_embedding(
        coordinates=pd.DataFrame([[1, 2]], index=["other"]),
        metadata=pd.DataFrame({"saved_score": [0]}, index=["other"]),
    )
    other_ax = scrfu.pl.rfu_umap(
        other, color="saved_score", color_mode="continuous", norm=norm, cmap=cmap, colorbar=False
    )
    np.testing.assert_allclose(_facecolors(other_ax)[0], _facecolors(ax)[1])
    assert_frame_equal(original, panel_embedding.metadata)
    np.testing.assert_array_equal(coordinates, panel_embedding.coordinates)
    assert dict(matplotlib.rcParams) == settings


@pytest.mark.parametrize("dtype", ["Int64", "Float64"])
def test_umap_nullable_constant_and_all_missing(panel_embedding, dtype):
    data = panel_embedding
    data.metadata["score"] = pd.array([7, pd.NA, 7, 7, 7, 7], dtype=dtype)
    ax = scrfu.pl.rfu_umap(data, color="score", color_mode="continuous")
    assert (ax.collections[0].norm.vmin, ax.collections[0].norm.vmax) == (6.5, 7.5)
    data.metadata["score"] = pd.array([pd.NA] * 6, dtype=dtype)
    with pytest.raises(ValueError, match="All continuous values are missing"):
        scrfu.pl.rfu_umap(data, color="score", color_mode="continuous")
    ax = scrfu.pl.rfu_umap(data, color="score", color_mode="continuous", vmin=-1, vmax=2)
    np.testing.assert_array_equal(ax.collections[0].get_offsets(), data.coordinates)
    assert np.ma.getmaskarray(ax.collections[0].get_array()).all()
    assert (ax.collections[0].norm.vmin, ax.collections[0].norm.vmax) == (-1, 2)


def test_umap_incomplete_and_nonlinear_norm(panel_embedding):
    from matplotlib.colors import LogNorm, Normalize

    norm = Normalize(vmin=None, vmax=10)
    ax = scrfu.pl.rfu_umap(
        panel_embedding, color="saved_score", color_mode="continuous", norm=norm, colorbar=False
    )
    assert norm.vmin is None and ax.collections[0].norm.vmin == -2
    with pytest.raises(ValueError, match="every finite source value"):
        scrfu.pl.rfu_umap(
            panel_embedding, color="saved_score", color_mode="continuous", norm=LogNorm(0.1, 10)
        )
    panel_embedding.metadata["saved_score"] = [1, 2, 4, 8, 16, 32]
    ax = scrfu.pl.rfu_umap(
        panel_embedding, color="saved_score", color_mode="continuous", norm=LogNorm(1, 32)
    )
    assert isinstance(ax.collections[0].norm, LogNorm)


@pytest.mark.parametrize("value", ["bad", "1.2", np.inf, -np.inf, 1 + 2j, True])
def test_umap_rejects_invalid_scores_even_outside_display(panel_embedding, value):
    panel_embedding.metadata["saved_score"] = panel_embedding.metadata.saved_score.astype(object)
    panel_embedding.metadata.loc["c3", "saved_score"] = value
    with pytest.raises(ValueError, match="numeric|infinity"):
        scrfu.pl.rfu_umap(
            panel_embedding, color="saved_score", color_mode="continuous", display_cells=["c1"]
        )


@pytest.mark.parametrize(
    "options",
    [
        {"highlight": ["A"]},
        {"palette": {"A": "red"}},
        {"labels": {}},
        {"category_order": ["A"]},
        {"qualification_col": "flag"},
        {"eligible_col": "flag"},
        {"vmin": 2, "vmax": 1},
        {"vmin": 1, "vmax": 1},
        {"vmin": np.inf},
        {"norm": "invalid"},
    ],
)
def test_umap_continuous_incompatible_options(panel_embedding, options):
    with pytest.raises(ValueError):
        scrfu.pl.rfu_umap(panel_embedding, color="saved_score", color_mode="continuous", **options)


def test_umap_norm_conflicts_and_colorbar_axes(panel_embedding):
    from matplotlib.colors import Normalize

    fig, (ax, cax) = plt.subplots(1, 2)
    other = plt.subplots()[1]
    for options in [
        {"norm": Normalize(0, 1), "vmin": 0},
        {"cax": cax, "colorbar": False},
        {"cax": ax},
        {"cax": other},
    ]:
        with pytest.raises(ValueError):
            scrfu.pl.rfu_umap(
                panel_embedding, color="saved_score", color_mode="continuous", ax=ax, **options
            )


@pytest.mark.parametrize("rasterized", [False, True])
def test_umap_legend_and_all_point_rasterization(panel_embedding, rasterized):
    panel_embedding.metadata["saved_qualification"] = [True, False, True, False, True, False]
    for options in [
        {},
        {"highlight": ["Z", "B"]},
        {"qualification_col": "saved_qualification"},
        {"color": "saved_score", "color_mode": "continuous"},
    ]:
        ax = scrfu.pl.rfu_umap(
            panel_embedding,
            rasterized=rasterized,
            legend_loc="upper left",
            legend_bbox_to_anchor=(1.02, 1),
            legend_ncols=2,
            legend_fontsize=7,
            **options,
        )
        assert all(c.get_rasterized() == rasterized for c in ax.collections)
        legend = ax.get_legend()
        assert legend._ncols == (1 if options.get("color_mode") == "continuous" else 2)
        assert legend._loc == 2
        assert all(t.get_fontsize() == 7 and not t.get_rasterized() for t in legend.texts)
        assert not ax.xaxis.get_rasterized()


@pytest.mark.parametrize(
    "options",
    [
        {"legend_ncols": 0},
        {"legend_ncols": True},
        {"legend_bbox_to_anchor": (1,)},
        {"legend_bbox_to_anchor": (np.nan, 1)},
        {"rasterized": "yes"},
        {"legend_fontsize": -1},
        {"legend_fontsize": "not-a-size"},
        {"color_mode": "guess"},
        {"vmin": 0},
    ],
)
def test_umap_invalid_composition_options(panel_embedding, options):
    with pytest.raises(ValueError):
        scrfu.pl.rfu_umap(panel_embedding, **options)


def test_umap_comparison_example_exports_synthetic_inputs(tmp_path):
    import hashlib
    import json

    example = runpy.run_path(str(Path(__file__).parents[1] / "examples/umap_composition.py"))
    out = tmp_path / "review"
    manifest = example["render_comparison"](out, point_cloud_cells=300)
    assert manifest["source_cells"] == 72
    assert manifest["rfu_counts"] == {"mock_A": 24, "mock_B": 24, "mock_C": 24}
    assert len(manifest["display_cells_panel_C"]) == 36
    assert manifest["missing_scores"] == 7
    assert manifest["synthetic"] and not manifest["embedding_fitted"]
    assert not manifest["rfu_assignment_executed"]
    xy = pd.read_csv(out / "coordinates.tsv", sep="\t", index_col=0)
    rows = pd.read_csv(out / "metadata.tsv", sep="\t")
    assert xy.index.tolist() == rows.cell_id.tolist()
    selected = rows.loc[rows.cell_id.isin(manifest["display_cells_panel_C"])]
    assert selected.rfu_label.value_counts().to_dict() == {"mock_B": 18, "mock_C": 18}
    assert len(pd.read_csv(out / "point_cloud_coordinates.tsv", sep="\t")) == 300
    assert "<image" in (out / "synthetic_point_cloud.svg").read_text()
    assert "<text" in (out / "synthetic_point_cloud.svg").read_text()
    for suffix in ["pdf", "svg", "png"]:
        assert (out / f"synthetic_umap_comparison.{suffix}").is_file()
    for name, digest in manifest["files"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    assert json.loads((out / "manifest.json").read_text())["point_cloud_cells"] == 300


def test_umap_many_category_colors_remain_stable():
    xy = pd.DataFrame(np.arange(20).reshape(10, 2), index=range(10))
    metadata = pd.DataFrame({"rfu_label": list(range(10))}, index=xy.index)
    full = scrfu.pl.rfu_umap(coordinates=xy, metadata=metadata)
    subset = scrfu.pl.rfu_umap(coordinates=xy, metadata=metadata, display_cells=[9, 1])
    highlight = scrfu.pl.rfu_umap(coordinates=xy, metadata=metadata, highlight=[9])
    np.testing.assert_allclose(_facecolors(subset), _facecolors(full)[[1, 9]])
    np.testing.assert_allclose(_facecolors(highlight, 1)[0], _facecolors(full)[9])


def test_umap_raw_source_order_and_immutability_without_expression(panel_embedding):
    from pandas.testing import assert_frame_equal

    class Source:
        obs = panel_embedding.metadata.copy(deep=True)
        obsm = {"X_umap": panel_embedding.coordinates.copy()}

        @property
        def X(self):
            pytest.fail("Plotting saved coordinates must not inspect expression")

    source = Source()
    original = source.obs.copy(deep=True)
    coords = source.obsm["X_umap"].copy()
    ax = scrfu.pl.rfu_umap(source, color="saved_score", color_mode="continuous", colorbar=False)
    np.testing.assert_array_equal(ax.collections[0].get_offsets(), coords)
    np.testing.assert_array_equal(source.obsm["X_umap"], coords)
    assert_frame_equal(original, source.obs)
