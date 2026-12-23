from __future__ import annotations

import json
from dataclasses import fields

import numpy as np
import pandas as pd
import pytest

import scrfu


def inputs():
    rfu = pd.DataFrame(
        {
            "variant_id": [
                "1:10:A:G",
                "1:20:C:T",
                "1:30:A:G",
                "1:40:A:C",
                "1:100:A:C",
                "2:10:A:C",
                "1:10:A:G",
                "rs5",
            ],
            "rfu_label": [
                "mock_A",
                "mock_A",
                "mock_A",
                "mock_B",
                "mock_A",
                "mock_A",
                "mock_A",
                "mock_A",
            ],
            "reference_identity": [
                "ref_A",
                "ref_A",
                "ref_A",
                "ref_B",
                "ref_A",
                "ref_A",
                "ref_A",
                "ref_A",
            ],
            "genome_build": ["GRCh38"] * 6 + ["GRCh37", "GRCh38"],
            "source": ["synthetic"] * 8,
            "pvalue": [0.01, 0, None, 0.1, 0.2, 0.3, 0.4, None],
            "beta": [-2.0, 0, 3, 4, 5, 6, 7, None],
            "effect_allele": ["A", "T", "A", "A", "A", "A", "A", None],
        }
    )
    rfu = pd.concat([rfu, rfu.iloc[[0]]], ignore_index=True)
    eqtl = pd.DataFrame(
        {
            "variant_id": ["1:10:A:G", "1:30:G:A", "1:20:C:T"],
            "gene": ["mock_gene", "mock_gene", "other_gene"],
            "source": ["synthetic"] * 3,
            "genome_build": ["GRCh38"] * 3,
            "pvalue": [1e-4, 0.05, 0.1],
            "beta": [0.1, -0.1, 0.2],
            "pip": [0.95, None, 0.2],
            "effect_allele": ["G", "A", "T"],
        }
    )
    caqtl = pd.DataFrame(
        {
            "variant_id": ["1:20:C:T"],
            "peak": ["mock_peak"],
            "source": ["synthetic"],
            "genome_build": ["GRCh38"],
            "pvalue": [0.1],
            "beta": [10.0],
        }
    )
    return {"rfu_qtl": rfu, "eqtl": eqtl, "caqtl": caqtl}


def prepare(**kwargs):
    options = dict(
        genome_build="GRCh38",
        chromosome="chr1",
        start=5,
        end=50,
        rfu_label="mock_A",
        gene="mock_gene",
        zero_pvalue="floor",
        pvalue_floor=1e-6,
    )
    options.update(kwargs)
    return scrfu.tl.prepare_regulatory_locus(**inputs(), **options)


def test_independent_locus_counts_values_exact_matching_and_input_immutability():
    tables = inputs()
    before = {name: frame.copy(deep=True) for name, frame in tables.items()}
    result = scrfu.tl.prepare_regulatory_locus(
        **tables,
        genome_build="hg38",
        chromosome="1",
        start=5,
        end=50,
        rfu_label="mock_A",
        gene="mock_gene",
        zero_pvalue="floor",
        pvalue_floor=1e-6,
    )
    assert isinstance(result, scrfu.tl.RegulatoryLocusResult)
    q = result.coverage.set_index("layer")
    assert q.loc[
        "rfu_qtl",
        [
            "input_records",
            "duplicate_records",
            "unique_records",
            "excluded_build",
            "unresolved_in_build",
            "outside_locus",
            "excluded_filters",
            "selected_records",
            "plotted_records",
            "missing_measure",
            "zero_pvalue_censored",
        ],
    ].tolist() == [9, 1, 8, 1, 1, 2, 1, 3, 2, 1, 1]
    assert q.loc["eqtl", "selected_records"] == 2
    assert not q.loc["gwas", "supplied"]
    assert len(result.points) == 6
    points = result.points.loc[result.points.layer.eq("rfu_qtl")].set_index("variant_key")
    assert points.loc["1:10:A:G", "plot_value"] == 2
    assert points.loc["1:20:C:T", "pvalue"] == 0
    assert points.loc["1:20:C:T", "plot_value"] == 6
    assert points.loc["1:20:C:T", "zero_p_censored"]
    assert points.shared_exact.to_dict() == {"1:10:A:G": True, "1:20:C:T": True, "1:30:A:G": False}
    eqtl = result.points.loc[result.points.layer.eq("eqtl")].set_index("variant_key")
    assert eqtl.shared_exact.to_dict() == {"1:10:A:G": True, "1:30:G:A": False}
    assert result.provenance["reference_compatibility"]["status"] == "verified"
    assert (
        result.tracks.loc[result.tracks.layer.eq("gwas"), "status"].iloc[0]
        == "unsupplied_or_unavailable"
    )
    for name, frame in tables.items():
        pd.testing.assert_frame_equal(frame, before[name])
    json.dumps(result.provenance, allow_nan=False)


def test_zero_policy_is_explicit_no_positive_pvalue_clipping():
    with pytest.raises(ValueError, match="zero p-values"):
        prepare(zero_pvalue="raise", pvalue_floor=None)
    excluded = prepare(zero_pvalue="exclude", pvalue_floor=None)
    assert excluded.coverage.zero_pvalue_excluded.sum() == 1
    assert excluded.points.plot_status.eq("zero_pvalue_excluded").sum() == 1
    floor = prepare(pvalue_floor=0.1)
    # The supplied floor applies only to literal zero; positive 1e-4 remains 4.
    assert floor.points.loc[floor.points.layer.eq("eqtl"), "plot_value"].max() == 4
    for value in (0, 1, np.nan, np.inf, -1, None, True):
        with pytest.raises(ValueError, match="pvalue_floor"):
            prepare(pvalue_floor=value)
    with pytest.raises(ValueError, match="only meaningful"):
        prepare(zero_pvalue="exclude")


def test_effects_on_separate_scales_and_supplied_pip():
    result = prepare(measure={"rfu_qtl": "beta", "eqtl": "pip", "caqtl": "beta"})
    rfu = result.points.loc[result.points.layer.eq("rfu_qtl")].set_index("variant_key")
    assert rfu.plot_value.to_dict() == {"1:10:A:G": -2, "1:20:C:T": 0, "1:30:A:G": 3}
    eqtl = result.points.loc[result.points.layer.eq("eqtl")]
    assert eqtl.plot_value.dropna().tolist() == [0.95]
    assert result.points.loc[result.points.layer.eq("caqtl"), "plot_value"].tolist() == [10]
    gwas = pd.DataFrame(
        {
            "variant_id": ["1:10:A:G"],
            "trait": ["mock_trait"],
            "source": ["invented"],
            "genome_build": ["GRCh38"],
            "odds_ratio": [0.5],
        }
    )
    odds = prepare(gwas=gwas, measure={"rfu_qtl": "beta", "gwas": "odds_ratio"})
    assert odds.points.loc[odds.points.layer.eq("gwas"), "plot_value"].tolist() == [0.5]
    with pytest.raises(ValueError, match="only on a GWAS"):
        prepare(measure="odds_ratio")


def test_reference_selection_checked_after_declared_filters_without_remapping():
    with pytest.raises(ValueError, match="incompatible RFU reference"):
        prepare(rfu_label=None)
    selected = prepare(rfu_label=None, reference_identity="ref_A")
    assert set(selected.points.loc[selected.points.layer.eq("rfu_qtl"), "reference_identity"]) == {
        "ref_A"
    }
    tables = inputs()
    tables["rfu_qtl"].loc[1, "reference_identity"] = None
    with pytest.raises(ValueError, match="partially missing"):
        scrfu.tl.prepare_regulatory_locus(
            **tables, genome_build="GRCh38", chromosome="1", start=5, end=35
        )
    unverified = scrfu.tl.prepare_regulatory_locus(
        tables["rfu_qtl"].drop(columns="reference_identity"),
        genome_build="GRCh38",
        chromosome="1",
        start=5,
        end=15,
    )
    assert unverified.provenance["reference_compatibility"]["status"] == "unverified"
    typed = tables["rfu_qtl"].iloc[:2].copy()
    typed["reference_identity"] = pd.Series([1, True], dtype=object)
    result = scrfu.tl.prepare_regulatory_locus(
        typed, genome_build="GRCh38", chromosome="1", start=5, end=35, reference_identity=1
    )
    assert len(result.points) == 1 and result.points.position.iloc[0] == 10


def test_empty_missing_measures_filters_and_order_are_audited():
    a = prepare()
    tables = {k: v.sample(frac=1, random_state=3) for k, v in inputs().items()}
    b = scrfu.tl.prepare_regulatory_locus(
        **tables,
        genome_build="GRCh38",
        chromosome="1",
        start=5,
        end=50,
        rfu_label="mock_A",
        gene="mock_gene",
        zero_pvalue="floor",
        pvalue_floor=1e-6,
    )
    for field in fields(a):
        left, right = getattr(a, field.name), getattr(b, field.name)
        if isinstance(left, pd.DataFrame):
            pd.testing.assert_frame_equal(left, right)
        else:
            assert left == right
    empty = prepare(start=200, end=300)
    assert empty.points.empty
    assert (
        empty.tracks.loc[empty.tracks.layer.eq("rfu_qtl"), "status"].iloc[0]
        == "no_selected_records"
    )
    filtered = prepare(source="absent", context="absent")
    assert filtered.points.empty and filtered.coverage.excluded_filters.sum() == 8
    for kwargs in (
        {"start": 0},
        {"end": 2},
        {"start": 1.5},
        {"chromosome": ""},
        {"measure": "inferred_confidence"},
    ):
        with pytest.raises(ValueError):
            prepare(**kwargs)


def test_locus_artists_composition_rasterization_and_no_automatic_save_show(monkeypatch):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    def fail(*args, **kwargs):
        raise AssertionError("No automatic show/save")

    monkeypatch.setattr(plt, "show", fail)
    monkeypatch.setattr(plt, "savefig", fail)
    result = prepare()
    fig, axes = plt.subplots(4, 1)
    for (_, track), ax in zip(result.tracks.iterrows(), axes, strict=True):
        returned = scrfu.pl.regulatory_locus(
            result, track=track.track_id, ax=ax, rasterized=True, legend=False
        )
        assert returned is ax
        assert ax.get_xlim() == (5, 50)
        assert all(artist.get_rasterized() for artist in ax.collections)
        assert ax.get_legend() is None
    rfu_offsets = np.concatenate([artist.get_offsets().data for artist in axes[0].collections])
    np.testing.assert_allclose(sorted(rfu_offsets.tolist()), [[10, 2], [20, 6]])
    assert "unavailable" in axes[3].texts[0].get_text()
    with pytest.raises(ValueError, match="separate Axes"):
        scrfu.pl.regulatory_locus(result)
    with pytest.raises(ValueError, match="track_id"):
        scrfu.pl.regulatory_locus(result, track="unknown")
    with pytest.raises(TypeError, match="RegulatoryLocusResult"):
        scrfu.pl.regulatory_locus(pd.DataFrame())
    single = prepare(source="synthetic", gene="no_gene", peak="no_peak", measure="beta")
    new_ax = scrfu.pl.regulatory_locus(single)
    assert isinstance(new_ax, type(axes[0]))
    plt.close("all")


def test_saved_negative_log_p_values_without_reconstructing_underflowed_p():
    frame = inputs()["rfu_qtl"].iloc[:3].drop(columns="pvalue").copy()
    frame["neg_log10_pvalue"] = pd.array([400, 0, None], dtype="Float64")
    before = frame.copy(deep=True)
    result = scrfu.tl.prepare_regulatory_locus(
        frame,
        genome_build="GRCh38",
        chromosome="1",
        start=5,
        end=35,
        measure="supplied_neg_log10_pvalue",
    )
    assert result.points.set_index("variant_key").plot_value.dropna().to_dict() == {
        "1:10:A:G": 400,
        "1:20:C:T": 0,
    }
    assert result.points.pvalue.isna().all() and not result.points.zero_p_censored.any()
    assert result.coverage.missing_measure.sum() == 1
    pd.testing.assert_frame_equal(frame, before)
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    ax = scrfu.pl.regulatory_locus(result)
    assert ax.collections[0].get_offsets()[:, 1].tolist() == [400, 0]
    assert ax.get_ylabel() == "Supplied −log₁₀(p)"
    plt.close("all")


@pytest.mark.parametrize("value", [-1, np.inf, -np.inf, True, "invalid"])
def test_saved_negative_log_p_values_reject_invalid_statistics(value):
    frame = inputs()["rfu_qtl"].iloc[:1].assign(neg_log10_pvalue=value)
    with pytest.raises(ValueError, match="neg_log10_pvalue"):
        scrfu.tl.prepare_regulatory_locus(
            frame,
            genome_build="GRCh38",
            chromosome="1",
            start=5,
            end=15,
            measure="supplied_neg_log10_pvalue",
        )


def test_locus_explicit_shared_limits_guides_and_exact_highlight_semantics():
    pytest.importorskip("matplotlib")
    from copy import deepcopy

    import matplotlib.pyplot as plt

    result = prepare()
    before = deepcopy(result)
    fig, axes = plt.subplots(2, 1)
    for layer, ax in zip(("rfu_qtl", "eqtl"), axes, strict=True):
        track = result.tracks.loc[result.tracks.layer.eq(layer), "track_id"].iloc[0]
        assert (
            scrfu.pl.regulatory_locus(
                result,
                track=track,
                ax=ax,
                ylim=(0, 7),
                variant_guides=["1:10:A:G", "1:20:C:T"],
            )
            is ax
        )
        assert ax.get_ylim() == (0, 7)
        assert [line.get_xdata()[0] for line in ax.lines] == [10, 20]
        assert all(line.get_label() == "_nolegend_" for line in ax.lines)
    # RFU 20 matches caQTL only, not selected eQTL: highlighting is RFU–external,
    # not a claim that both molecular layers share the same variant.
    assert result.points.loc[
        result.points.layer.eq("rfu_qtl") & result.points.position.eq(20), "shared_exact"
    ].item()
    assert not result.points.loc[result.points.layer.eq("eqtl"), "position"].eq(20).any()
    for f in fields(result):
        left, right = getattr(result, f.name), getattr(before, f.name)
        if isinstance(left, pd.DataFrame):
            pd.testing.assert_frame_equal(left, right)
        else:
            assert left == right
    # Different original effect scales retain separate automatic limits.
    effects = prepare(measure="beta")
    fig, axes = plt.subplots(2, 1)
    for layer, ax in zip(("rfu_qtl", "eqtl"), axes, strict=True):
        scrfu.pl.regulatory_locus(
            effects,
            track=effects.tracks.loc[effects.tracks.layer.eq(layer), "track_id"].iloc[0],
            ax=ax,
        )
        assert not ax.lines
    assert axes[0].get_ylim() != axes[1].get_ylim()
    plt.close("all")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"ylim": (0, 0)},
        {"ylim": (1, 0)},
        {"ylim": (0, np.inf)},
        {"ylim": (0,)},
        {"ylim": ("bad", 1)},
        {"variant_guides": "1:10:A:G"},
        {"variant_guides": [10]},
        {"variant_guides": ["1:10:A:G", "1:10:A:G"]},
        {"variant_guides": ["1:999:A:G"]},
    ],
)
def test_locus_invalid_display_controls_fail_without_mutating_input(kwargs):
    pytest.importorskip("matplotlib")
    result = prepare()
    before = result.points.copy(deep=True)
    track = result.tracks.track_id.iloc[0]
    with pytest.raises(ValueError, match="ylim|variant_guides"):
        scrfu.pl.regulatory_locus(result, track=track, **kwargs)
    pd.testing.assert_frame_equal(result.points, before)


@pytest.mark.parametrize(("start", "end"), [(10, 10), (10, 11), (19, 21)])
def test_locus_short_intervals_label_whole_bases_once(start, end):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    result = prepare(start=start, end=end)
    fig, ax = plt.subplots()
    try:
        scrfu.pl.regulatory_locus(result, track=result.tracks.track_id.iloc[0], ax=ax)
        limits = (start, end) if start != end else (start - 0.5, end + 0.5)
        assert ax.get_xlim() == limits
        ticks = [
            (label.get_position()[0], label.get_text())
            for label in ax.get_xticklabels()
            if limits[0] <= label.get_position()[0] <= limits[1]
        ]
        assert ticks == [(i, str(i)) for i in range(start, end + 1)]
    finally:
        plt.close(fig)


@pytest.mark.parametrize("end", [123_456_014, 123_456_101])
def test_locus_long_coordinates_fit_a_narrow_shared_axis(end):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    start = 123_456_001
    result = prepare(start=start, end=end)
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(4, 4), layout="constrained")
    try:
        for ax, track in zip(axes, result.tracks.track_id[:2], strict=True):
            scrfu.pl.regulatory_locus(result, track=track, ax=ax)
        fig.canvas.draw()
        assert not axes[0].get_xlabel()
        assert axes[1].get_xlabel() == "GRCh38 chromosome 1 position (bp)"
        labels = [
            label for label in axes[1].get_xticklabels() if start <= label.get_position()[0] <= end
        ]
        assert len(labels) >= 2
        for label in labels:
            assert label.get_text() == f"{label.get_position()[0]:,.0f}"
        boxes = [label.get_window_extent() for label in labels]
        assert all(left.x1 < right.x0 for left, right in zip(boxes[:-1], boxes[1:], strict=True))
    finally:
        plt.close(fig)


def test_locus_keeps_custom_ticks_and_describes_exact_matches_and_floors():
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    result = prepare()
    fig, ax = plt.subplots()
    try:
        ax.set_xticks([10, 20], ["first", "second"])
        scrfu.pl.regulatory_locus(result, track=result.tracks.track_id.iloc[0], ax=ax)
        assert ax.get_xticks().tolist() == [10, 20]
        assert [label.get_text() for label in ax.get_xticklabels()] == ["first", "second"]
        assert ax.get_legend_handles_labels()[1] == [
            "Exact RFU–external match",
            "Exact RFU–external match (zero p at display floor)",
        ]
    finally:
        plt.close(fig)
