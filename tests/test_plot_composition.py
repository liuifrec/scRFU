"""Numerical and Axes contracts for composing existing plotting families."""

from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import Normalize, to_rgba
from pandas.testing import assert_frame_equal

import scrfu
from scrfu.regulatory import RegulatoryTriangulationResult


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def abundance():
    return SimpleNamespace(
        obs=pd.DataFrame(
            {"sample": ["s1"] * 3 + ["s2"] * 3, "rfu_label": ["r1", "r1", "r2", "r1", "r2", "r3"]}
        )
    )


def regulatory():
    # r1 has two layers across different variants, not same-variant evidence.
    associations = pd.DataFrame(
        {
            "variant_id": ["1:100:A:G", "1:200:C:T"],
            "rfu_label": ["r1", "r1"],
            "genome_build": "GRCh38",
            "source": "synthetic",
        }
    )
    eqtl = pd.DataFrame(
        {
            "variant_id": ["1:100:A:G"],
            "gene": ["G1"],
            "genome_build": "GRCh38",
            "source": "synthetic",
        }
    )
    caqtl = pd.DataFrame(
        {
            "variant_id": ["1:200:C:T"],
            "peak": ["P1"],
            "genome_build": "GRCh38",
            "source": "synthetic",
        }
    )
    return scrfu.tl.regulatory_triangulation(associations, eqtl=eqtl, caqtl=caqtl)


def heatmap_case(name):
    matrix = pd.DataFrame([[0.0, 0.25], [0.5, 1.0]], index=["s1", "s2"], columns=["s1", "s2"])
    if name == "rfu_heatmap":
        return abundance(), {"groupby": "sample"}
    if name == "rfu_phenotype_heatmap":
        return pd.DataFrame(
            {
                "rfu_label": ["r1", "r1"],
                "phenotype": ["A", "B"],
                "phenotype_specific_proportion": [0.25, 1.0],
            }
        ), {}
    if name == "regulatory_evidence_heatmap":
        return regulatory(), {}
    return matrix, {}


@pytest.mark.parametrize(
    "name",
    [
        "rfu_heatmap",
        "rfu_metric_heatmap",
        "rfu_overlap_heatmap",
        "rfu_phenotype_heatmap",
        "regulatory_evidence_heatmap",
    ],
)
def test_shared_heatmap_scale_colorbar_axes_and_immutability(name, monkeypatch):
    data, kwargs = heatmap_case(name)
    before = data.copy(deep=True) if isinstance(data, pd.DataFrame) else None
    monkeypatch.setattr(plt, "show", lambda: pytest.fail("automatic show"))
    function = getattr(scrfu.pl, name)
    fig, (left, right, cax) = plt.subplots(1, 3)
    scale = Normalize(0, 1)
    assert function(data, **kwargs, ax=left, norm=scale, cmap="cividis", colorbar=False) is left
    assert function(data, **kwargs, ax=right, vmin=0, vmax=1, cmap="cividis", cax=cax) is right
    assert len(fig.axes) == 3
    assert left.images[0].colorbar is None
    assert right.images[0].colorbar.ax is cax
    assert left.images[0].norm is not scale
    assert left.images[0].get_clim() == right.images[0].get_clim() == (0, 1)
    np.testing.assert_allclose(left.images[0].to_rgba([0.25]), right.images[0].to_rgba([0.25]))
    assert (scale.vmin, scale.vmax) == (0, 1)
    if before is not None:
        assert_frame_equal(data, before)


@pytest.mark.parametrize(
    "options",
    [
        {"norm": "linear"},
        {"norm": Normalize(0, 1), "vmin": 0},
    ],
)
def test_invalid_normalization(options):
    with pytest.raises(ValueError, match="norm"):
        scrfu.pl.rfu_metric_heatmap(pd.DataFrame([[0.0, 1.0]]), **options)


def test_colorbar_axes_validation_and_unset_norm_does_not_mutate_caller():
    fig, (ax, cax) = plt.subplots(1, 2)
    matrix = pd.DataFrame([[2.0, 4.0]])
    for options in ({"cax": ax}, {"cax": cax, "colorbar": False}, {"cax": plt.subplots()[1]}):
        with pytest.raises(ValueError, match="cax"):
            scrfu.pl.rfu_metric_heatmap(matrix, ax=ax, **options)
    scale = Normalize()
    scrfu.pl.rfu_metric_heatmap(matrix, ax=ax, norm=scale, colorbar=False)
    assert (scale.vmin, scale.vmax) == (None, None)
    assert not scale.callbacks.callbacks
    assert ax.images[0].get_clim() == (2, 4)


def test_metric_standardization_keeps_unknown_entries_and_observed_constant_zero():
    data = pd.DataFrame({"varying": [1.0, np.nan, 3.0], "constant": [2.0, 2.0, np.nan]})
    before = data.copy(deep=True)
    ax = scrfu.pl.rfu_metric_heatmap(data, top_n=None, row_standardize=True, colorbar=False)
    observed = ax.images[0].get_array()
    np.testing.assert_array_equal(
        np.ma.getmaskarray(observed), [[False, True, False], [False, False, True]]
    )
    np.testing.assert_allclose(observed.compressed(), [-1.0, 1.0, 0.0, 0.0])
    assert_frame_equal(data, before)


def test_phenotype_null_and_absent_stay_missing_but_explicit_zero_stays_zero():
    data = pd.DataFrame(
        {
            "rfu_label": ["r1", "r1", "r2"],
            "phenotype": ["A", "B", "A"],
            "phenotype_specific_proportion": pd.array([0.0, pd.NA, 1.0], dtype="Float64"),
        }
    )
    before = data.copy(deep=True)
    ax = scrfu.pl.rfu_phenotype_heatmap(data, top_n=None, colorbar=False)
    observed = ax.images[0].get_array()
    np.testing.assert_array_equal(np.ma.getmaskarray(observed), [[False, True], [False, True]])
    np.testing.assert_allclose(observed.compressed(), [0.0, 1.0])
    assert_frame_equal(data, before)


def test_bar_palette_order_legend_preserve_complete_denominator():
    data = abundance()
    before = data.obs.copy(deep=True)
    palette = {"r1": "#0072B2", "r2": "#D55E00", "r3": "#009E73"}
    fig, ax = plt.subplots()
    assert (
        scrfu.pl.rfu_bar(
            data,
            "sample",
            top_n=2,
            ax=ax,
            palette=palette,
            rfu_order=["r2", "r1"],
            group_order=["s2", "s1"],
            legend=False,
        )
        is ax
    )
    assert ax.get_legend() is None
    assert [t.get_text() for t in ax.get_xticklabels()] == ["s2", "s1"]
    assert [p.get_height() for p in ax.patches] == pytest.approx([1 / 3, 1 / 3, 1 / 3, 2 / 3])
    assert ax.patches[0].get_facecolor() == to_rgba(palette["r2"])
    assert ax.patches[2].get_facecolor() == to_rgba(palette["r1"])
    assert_frame_equal(data.obs, before)


def test_nullable_phenotype_mask_preserves_historical_prevalence_denominator():
    data = pd.DataFrame(
        {
            "rfu_label": ["sparse", "sparse", "complete", "complete"],
            "phenotype": ["A", "B", "A", "B"],
            "phenotype_specific_proportion": pd.array([1, pd.NA, 1, 1], dtype="Float64"),
        }
    )
    ax = scrfu.pl.rfu_phenotype_heatmap(data, min_prevalence=0.75, colorbar=False)
    assert [t.get_text() for t in ax.get_yticklabels()] == ["complete"]
    assert ax.images[0].get_array().tolist() == [[1, 1]]


def test_bar_literal_numeric_and_string_identifiers_keep_distinct_palettes():
    data = SimpleNamespace(obs=pd.DataFrame({"sample": ["one", "one"], "rfu_label": [1, "1"]}))
    ax = scrfu.pl.rfu_bar(data, "sample", rfu_order=["1", 1], palette={1: "blue", "1": "orange"})
    assert ax.patches[0].get_facecolor() == to_rgba("orange")
    assert ax.patches[1].get_facecolor() == to_rgba("blue")


@pytest.mark.parametrize(
    "options",
    [
        {"rfu_order": ["r1", "r1"]},
        {"rfu_order": ["r1", "missing"]},
        {"group_order": ["s1"]},
        {"palette": {"r1": "blue"}},
    ],
)
def test_bar_rejects_incomplete_or_ambiguous_display_schema(options):
    with pytest.raises(ValueError, match="identifier"):
        scrfu.pl.rfu_bar(abundance(), "sample", top_n=2, **options)


def test_regulatory_plot_remains_rfu_union_not_same_variant_support():
    result = regulatory()
    assert isinstance(result, RegulatoryTriangulationResult)
    assert not (result.variant_summary.has_eqtl & result.variant_summary.has_caqtl).any()
    ax = scrfu.pl.regulatory_evidence_heatmap(result, vmin=0, vmax=1, colorbar=False)
    np.testing.assert_array_equal(ax.images[0].get_array()[0, :4], [1, 1, 1, 0])
    assert "RFU unions" in ax.get_title()
