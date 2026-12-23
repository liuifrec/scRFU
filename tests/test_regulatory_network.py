from __future__ import annotations

import json
from dataclasses import fields

import numpy as np
import pandas as pd
import pytest

import scrfu
from examples.regulatory_overlap import synthetic_inputs


def test_complete_graph_contains_only_actual_variant_to_target_associations():
    result = scrfu.tl.regulatory_triangulation(**synthetic_inputs())
    network = scrfu.tl.prepare_regulatory_network(result, max_variants=None)
    assert isinstance(network, scrfu.tl.RegulatoryNetworkResult)
    # 4 RFUs (including unresolved D), 3 variants, 3 genes and 3 peaks.
    assert len(network.nodes) == 13 and len(network.edges) == 10
    assert network.nodes.groupby("kind").size().to_dict() == {
        "gene": 3,
        "peak": 3,
        "rfu": 4,
        "variant": 3,
    }
    nodes = network.nodes.set_index("node_id")
    assert network.edges.source.map(nodes.kind).eq("variant").all()
    assert set(network.edges.target.map(nodes.kind)) == {"rfu", "gene", "peak"}
    assert network.edges.edge_id.is_unique
    rfu_edges = network.edges.loc[network.edges.layer.eq("rfu_qtl")]
    assert set(rfu_edges.record_id) == set(
        result.harmonized_rfu_qtl.loc[result.harmonized_rfu_qtl.variant_key.notna(), "record_id"]
    )
    for edge in network.edges.loc[~network.edges.layer.eq("rfu_qtl")].itertuples():
        matched = result.matched_evidence.loc[
            result.matched_evidence.evidence_record_id.eq(edge.record_id)
            & result.matched_evidence.evidence_layer.eq(edge.layer)
        ]
        assert len(matched) > 0 and matched.shared_variant_exact.all()
        assert json.loads(edge.matched_rfu_record_ids) == sorted(set(matched.rfu_record_id))
        assert edge.variant_key == matched.evidence_variant_key.iloc[0]
    unresolved = network.nodes.loc[
        network.nodes.kind.eq("rfu") & network.nodes.label.eq("mock_D"), "node_id"
    ].iloc[0]
    assert unresolved not in set(network.edges.target)
    assert network.provenance["unresolved_rfu_records"] == 1
    assert network.provenance["displayed_variants"] == 3


def test_complete_tables_survive_display_limits_and_selection_is_deterministic():
    inputs = synthetic_inputs()
    result = scrfu.tl.regulatory_triangulation(**inputs)
    full = scrfu.tl.prepare_regulatory_network(result, max_variants=None)
    a = scrfu.tl.prepare_regulatory_network(result, max_variants=1)
    b = scrfu.tl.prepare_regulatory_network(
        scrfu.tl.regulatory_triangulation(
            **{k: v.sample(frac=1, random_state=2) for k, v in inputs.items()}
        ),
        max_variants=1,
    )
    for field in fields(a):
        left, right = getattr(a, field.name), getattr(b, field.name)
        if isinstance(left, pd.DataFrame):
            pd.testing.assert_frame_equal(left, right)
        else:
            assert left == right
    for name in ("nodes", "edges"):
        pd.testing.assert_frame_equal(getattr(full, name), getattr(a, name))
    assert len(a.display_nodes) == 3 and len(a.display_edges) == 2
    assert a.provenance["complete_edges"] == 10
    chosen = scrfu.tl.prepare_regulatory_network(
        result, rfu_labels=["mock_B"], variant_keys=["1:30:A:G"]
    )
    assert len(chosen.display_edges) == 5  # one RFU association + two genes + two peaks
    assert set(chosen.display_nodes.loc[chosen.display_nodes.kind.eq("rfu"), "label"]) == {"mock_B"}
    isolated = scrfu.tl.prepare_regulatory_network(result, rfu_labels=["mock_D"])
    assert len(isolated.display_nodes) == 1 and isolated.display_edges.empty
    for kwargs in (
        {"max_nodes": 2},
        {"rfu_labels": "mock_A"},
        {"rfu_labels": [1]},
        {"variant_keys": ["unseen"]},
        {"max_variants": 0},
    ):
        with pytest.raises(ValueError):
            scrfu.tl.prepare_regulatory_network(result, **kwargs)


def test_node_namespaces_contexts_and_reverse_exclusion_are_not_collapsed():
    inputs = synthetic_inputs()
    inputs["eqtl"] = pd.concat(
        [
            inputs["eqtl"],
            inputs["eqtl"].iloc[[0]].assign(gene="mock_A", context="context|A"),
            inputs["eqtl"].iloc[[0]].assign(gene="mock_A", context="context|B"),
            inputs["eqtl"].iloc[[0]].assign(variant_id="1:10:G:A", gene="reversed_only"),
        ],
        ignore_index=True,
    )
    result = scrfu.tl.regulatory_triangulation(**inputs)
    graph = scrfu.tl.prepare_regulatory_network(result)
    assert graph.provenance["excluded_reversed_pairs"] == 1
    assert "reversed_only" not in set(graph.nodes.label)
    same_label = graph.nodes.loc[graph.nodes.label.eq("mock_A")]
    assert len(same_label) == 3 and same_label.node_id.is_unique
    assert same_label.groupby("kind").size().to_dict() == {"gene": 2, "rfu": 1}
    assert graph.nodes.identity_json.map(json.loads).map(type).eq(list).all()


def test_network_composition_immutability_and_displayed_edges():
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    result = scrfu.tl.regulatory_triangulation(**synthetic_inputs())
    graph = scrfu.tl.prepare_regulatory_network(result, max_variants=1)
    copies = {
        f.name: getattr(graph, f.name).copy(deep=True)
        for f in fields(graph)
        if f.name != "provenance"
    }
    fig, ax = plt.subplots()
    assert (
        scrfu.pl.regulatory_network(graph, ax=ax, rasterized=True, palette={"rfu": "black"}) is ax
    )
    assert len(ax.lines) == 2
    assert all(artist.get_rasterized() for artist in ax.collections)
    for name, before in copies.items():
        pd.testing.assert_frame_equal(before, getattr(graph, name))
    empty = scrfu.tl.prepare_regulatory_network(result, rfu_labels=[])
    other = scrfu.pl.regulatory_network(empty, legend=False)
    assert other.get_legend() is None and "No resolved associations" in other.texts[0].get_text()
    with pytest.raises(ValueError, match="Palette keys"):
        scrfu.pl.regulatory_network(graph, palette={"unsupported": "red"})
    plt.close("all")


@pytest.mark.parametrize(
    "namespace,name",
    [
        ("tl", "RegulatoryEvidenceSource"),
        ("tl", "RegulatoryLookupResult"),
        ("tl", "lookup_regulatory_evidence"),
        ("tl", "RegulatoryLocusResult"),
        ("tl", "prepare_regulatory_locus"),
        ("tl", "RegulatoryNetworkResult"),
        ("tl", "prepare_regulatory_network"),
        ("pl", "regulatory_locus"),
        ("pl", "regulatory_network"),
        ("tl", "RegulatoryOverlapPlot"),
        ("tl", "prepare_regulatory_overlap_plot"),
        ("pl", "regulatory_overlap"),
    ],
)
def test_experimental_development_signatures_match_intentional_additions(namespace, name):
    import inspect
    from pathlib import Path

    snapshot = json.loads((Path(__file__).parents[1] / "docs/public_api_0.5.json").read_text())
    entry = next(
        e
        for e in snapshot["entries"]
        if e["namespace"] == f"scrfu.{namespace}" and e["name"] == name
    )
    module = getattr(scrfu, namespace)
    assert name in module.__all__ and entry["stability"] == "experimental"
    assert entry["signature"] == str(inspect.signature(getattr(module, name)))


def test_network_explicit_scope_labels_identify_metadata_without_significance():
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    inputs = synthetic_inputs()
    inputs["eqtl"] = inputs["eqtl"].assign(release="invented_release", context="invented_context")
    graph = scrfu.tl.prepare_regulatory_network(
        scrfu.tl.regulatory_triangulation(**inputs), max_variants=1
    )
    before = graph.display_nodes.copy(deep=True)
    fig, axes = plt.subplots(1, 2)
    scrfu.pl.regulatory_network(graph, ax=axes[0])
    assert not any("reference ID:" in text.get_text() for text in axes[0].texts)
    assert scrfu.pl.regulatory_network(graph, ax=axes[1], scope_labels=True) is axes[1]
    labels = "\n".join(text.get_text() for text in axes[1].texts)
    for expected in (
        "GRCh38",
        "reference ID: invented_reference",
        "source: invented",
        "release: invented_release",
        "context: invented_context",
    ):
        assert expected in labels
    pd.testing.assert_frame_equal(graph.display_nodes, before)
    assert len(axes[0].lines) == len(axes[1].lines) == 2
    with pytest.raises(ValueError, match="scope_labels"):
        scrfu.pl.regulatory_network(graph, scope_labels="significant")
    inputs["rfu_qtl"] = inputs["rfu_qtl"].drop(columns="reference_identity")
    graph = scrfu.tl.prepare_regulatory_network(
        scrfu.tl.regulatory_triangulation(**inputs), max_variants=1
    )
    ax = scrfu.pl.regulatory_network(graph, scope_labels=True)
    assert any("unverified (not supplied)" in text.get_text() for text in ax.texts)
    plt.close("all")


def test_network_batches_displayed_links_by_target_without_collapsing_records():
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.colors import to_hex

    inputs = synthetic_inputs()
    # Two distinct association records connect the same variant and gene.
    inputs["eqtl"] = pd.concat(
        [inputs["eqtl"], inputs["eqtl"].iloc[[0]].assign(beta=0.25)], ignore_index=True
    )
    graph = scrfu.tl.prepare_regulatory_network(
        scrfu.tl.regulatory_triangulation(**inputs), max_variants=2
    )
    palette = {"rfu": "#123456", "gene": "#789abc", "peak": "#333333"}
    fig, ax = plt.subplots()
    scrfu.pl.regulatory_network(graph, ax=ax, palette=palette, labels=False, rasterized=True)
    batches = {
        to_hex(artist.get_colors()[0]): artist
        for artist in ax.collections
        if isinstance(artist, LineCollection)
    }
    assert set(batches) == {palette["rfu"], palette["gene"]}
    assert len(ax.lines) == 1 and to_hex(ax.lines[0].get_color()) == palette["peak"]
    assert not ax.texts
    xy = graph.display_nodes.set_index("node_id")[["x", "y"]]
    for layer, kind in [("rfu_qtl", "rfu"), ("eqtl", "gene"), ("caqtl", "peak")]:
        rows = graph.display_edges.loc[graph.display_edges.layer.eq(layer)]
        expected = np.stack([xy.loc[rows.source], xy.loc[rows.target]], axis=1)
        if kind == "peak":
            np.testing.assert_array_equal([ax.lines[0].get_xydata()], expected)
        else:
            collection = batches[palette[kind]]
            np.testing.assert_array_equal(collection.get_segments(), expected)
            assert collection.get_rasterized()
    plt.close(fig)


@pytest.mark.parametrize("scoped", [False, True])
def test_network_labels_clear_markers_and_keep_isolated_rfus(scoped):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    inputs = synthetic_inputs()
    graph = scrfu.tl.prepare_regulatory_network(
        scrfu.tl.regulatory_triangulation(**inputs),
        rfu_labels=["mock_A", "mock_B", "mock_C", "mock_D"],
    )
    fig, ax = plt.subplots(figsize=(10, 5.6))
    scrfu.pl.regulatory_network(graph, ax=ax, node_size=144, fontsize=9, scope_labels=scoped)
    fig.canvas.draw()
    assert len(ax.texts) == len(graph.display_nodes)
    assert any(text.get_text().startswith("mock_D") for text in ax.texts)
    centers = ax.transData.transform(graph.display_nodes[["x", "y"]])
    radius = 6 * fig.dpi / 72
    for text in ax.texts:
        extent = text.get_window_extent().padded(radius)
        assert not any(extent.contains(*point) for point in centers), text.get_text()
    plt.close(fig)
