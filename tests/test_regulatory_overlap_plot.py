from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import scrfu
from examples.regulatory_overlap import synthetic_inputs


def summary():
    return scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(**synthetic_inputs()), conditional_col="independent"
    )


@pytest.mark.parametrize(
    "level,expected,denominator",
    [("variant", [1, 1, 1, 0], 3), ("variant_rfu", [1, 1, 2, 0], 4), ("rfu", [0, 0, 2, 1, 1], 4)],
)
def test_exclusive_units_values_normalization_and_input_immutability(level, expected, denominator):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    source = summary()
    before = source.counts.copy(deep=True)
    prepared = scrfu.tl.prepare_regulatory_overlap_plot(source, level=level)
    assert prepared.counts.n.tolist() == expected
    assert prepared.counts.denominator.eq(denominator).all()
    assert sum(expected) == denominator
    fig, axes = plt.subplots(1, 2)
    assert scrfu.pl.regulatory_overlap(prepared, ax=axes[0]) is axes[0]
    scrfu.pl.regulatory_overlap(source, level=level, normalize=True, ax=axes[1])
    np.testing.assert_allclose([bar.get_width() for bar in axes[0].patches], expected)
    np.testing.assert_allclose(
        [bar.get_width() for bar in axes[1].patches], np.array(expected) / denominator
    )
    assert "Exact ordered" in axes[0].get_xlabel() and "unsupplied: gwas" in axes[0].get_xlabel()
    pd.testing.assert_frame_equal(source.counts, before)
    plt.close("all")


@pytest.mark.parametrize(
    "view,expected",
    [("marginal", [2, 2, None]), ("high_pip", [1, 1, None]), ("conditional", [1, 2, None])],
)
def test_marginal_pip_conditional_and_unsupplied_are_distinct(view, expected):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    result = scrfu.tl.prepare_regulatory_overlap_plot(summary(), view=view)
    assert result.counts.n.iloc[:2].tolist() == expected[:2]
    assert pd.isna(result.counts.n.iloc[2]) and result.counts.status.iloc[2] == "unsupplied_layer"
    assert not result.provenance["exclusive"]
    ax = scrfu.pl.regulatory_overlap(result)
    assert len(ax.patches) == 2  # unknown is never a zero-height/zero-length bar
    assert any("not supplied" in t.get_text() for t in ax.texts)
    assert "overlap" in ax.get_title()
    plt.close("all")


def test_empty_unknown_reverse_and_invalid_options_are_explicit():
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    empty = scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(pd.DataFrame(), eqtl=pd.DataFrame(), caqtl=pd.DataFrame())
    )
    ax = scrfu.pl.regulatory_overlap(empty, normalize=True)
    assert not ax.patches and all(t.get_text() == "Undefined (0 / 0)" for t in ax.texts)
    unknown = scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(synthetic_inputs()["rfu_qtl"])
    )
    ax = scrfu.pl.regulatory_overlap(unknown)
    assert not ax.patches and all("Unknown" in t.get_text() for t in ax.texts)
    inputs = synthetic_inputs()
    inputs["eqtl"] = pd.concat(
        [inputs["eqtl"], inputs["eqtl"].iloc[[0]].assign(variant_id="1:10:G:A")]
    )
    reversed_summary = scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(**inputs), include_reversed=True
    )
    ax = scrfu.pl.regulatory_overlap(reversed_summary)
    assert "Exact + reversed" in ax.get_xlabel() and "1 reversed pairs" in ax.get_xlabel()
    for kwargs in ({"level": "cells"}, {"view": "causality"}, {"palette": {"not_a_metric": "red"}}):
        with pytest.raises(ValueError):
            scrfu.pl.regulatory_overlap(summary(), **kwargs)
    with pytest.raises(ValueError, match="conflict"):
        scrfu.pl.regulatory_overlap(
            scrfu.tl.prepare_regulatory_overlap_plot(summary()), level="rfu"
        )
    plt.close("all")


@pytest.mark.parametrize("view", ["exclusive", "marginal", "high_pip", "conditional"])
def test_comparison_stacks_the_original_rows_without_inventing_categories(view):
    source = summary()
    before = source.counts.copy(deep=True)
    prepared = scrfu.tl.prepare_regulatory_overlap_plot(source, level="all", view=view)
    expected = pd.concat(
        [
            scrfu.tl.prepare_regulatory_overlap_plot(source, level=k, view=view).counts
            for k in ("variant", "variant_rfu", "rfu")
        ],
        ignore_index=True,
    )
    pd.testing.assert_frame_equal(prepared.counts, expected)
    assert prepared.provenance["denominator"] == {"variant": 3, "variant_rfu": 4, "rfu": 4}
    assert prepared.counts.metric.eq("different_variants_only").sum() == int(view == "exclusive")
    prepared.provenance["denominator"]["rfu"] = -1
    assert source.provenance["denominators"]["rfu"] == 4
    pd.testing.assert_frame_equal(source.counts, before)


@pytest.mark.parametrize("normalize", [True, False])
def test_comparison_uses_per_unit_denominators_and_shows_structural_gaps(normalize):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba

    prepared = scrfu.tl.prepare_regulatory_overlap_plot(summary(), level="all")
    before = prepared.counts.copy(deep=True)
    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    try:
        assert (
            scrfu.pl.regulatory_overlap(
                prepared, ax=ax, normalize=normalize, palette={"same_variant_eqtl_caqtl": "purple"}
            )
            is ax
        )
        fig.canvas.draw()
        assert [label.get_text() for label in ax.get_xticklabels()] == [
            "Variants",
            "Variant–RFU pairs",
            "RFUs",
        ]
        assert [t.get_text() for t in ax.texts].count("N/A") == 2
        assert len(ax.patches) == 13
        assert "1 / 3" in [t.get_text() for t in ax.texts]
        assert "2 / 4" in [t.get_text() for t in ax.texts]
        bars = [bar for bar in ax.patches if bar.get_facecolor() == to_rgba("purple")]
        # Compare each bar to its own full-length baseline.
        ratios = [
            bar.get_width() / np.ptp(ax.collections[i].get_segments()[0][:, 0])
            for i, bar in enumerate(bars, start=6)
        ]
        np.testing.assert_allclose(ratios, [1 / 3 if normalize else 1 / 4, 2 / 4, 2 / 4])
        assert "Exact ordered" in ax.get_xlabel() and "unsupplied: gwas" in ax.get_xlabel()
        with pytest.raises(ValueError, match="conflict"):
            scrfu.pl.regulatory_overlap(prepared, ax=ax, level="rfu")
        pd.testing.assert_frame_equal(prepared.counts, before)
    finally:
        plt.close(fig)


def test_comparison_distinguishes_undefined_unknown_unsupplied_and_zero():
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    empty = scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(pd.DataFrame(), eqtl=pd.DataFrame(), caqtl=pd.DataFrame())
    )
    source = scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(**synthetic_inputs())
    )
    for case, view, message, n, bars in (
        (empty, "exclusive", "Undefined (0/0)", 13, 0),
        (source, "conditional", "Unknown", 6, 0),
        (source, "marginal", "Unsupplied", 3, 6),
        (source, "exclusive", "0 / 4", 3, 13),
    ):
        ax = scrfu.pl.regulatory_overlap(case, level="all", view=view, normalize=True)
        try:
            ax.figure.canvas.draw()
            assert [t.get_text() for t in ax.texts].count(message) == n
            assert len(ax.patches) == bars
            # Default size must contain the complete labels, including the audit.
            renderer = ax.figure.canvas.get_renderer()
            bounds = ax.get_tightbbox(renderer)
            assert ax.figure.bbox.contains(*bounds.min) and ax.figure.bbox.contains(*bounds.max)
        finally:
            plt.close(ax.figure)
