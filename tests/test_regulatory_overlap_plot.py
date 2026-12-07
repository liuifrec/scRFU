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
