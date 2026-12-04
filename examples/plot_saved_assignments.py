#!/usr/bin/env python3
"""Plot saved assignments with an installed scRFU; never execute RFU assignment.

See docs/saved_assignment_plots.md for the complete outside-checkout route.
TSV identifiers are read as literal strings (including leading zeros and 'NA').
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
from importlib.metadata import distribution
from pathlib import Path

import pandas as pd

import scrfu


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _installed_software() -> dict:
    package = distribution("scrfu")
    location = Path(scrfu.__file__).resolve()
    if not location.is_relative_to(Path(package.locate_file("")).resolve()):
        raise RuntimeError(
            "This example requires a non-editable installed scRFU, not a source import. "
            "Install the reviewed checkout with pip and remove source PYTHONPATH entries."
        )
    direct = json.loads(package.read_text("direct_url.json") or "{}")
    return {
        "version": scrfu.__version__,
        "git_commit": direct.get("vcs_info", {}).get("commit_id", "unknown"),
        "package_file": str(location),
        "python": platform.python_version(),
        "pandas": pd.__version__,
        "implementation_sha256": {
            name: _sha256(location.parent / name) for name in ["visualization.py", "_vdj_plots.py"]
        },
    }


def _assignment_provenance(input_path: Path, manifest_path: Path | None) -> dict:
    if manifest_path is None:
        return {"backend": "unknown", "synthetic_inputs": "unknown", "status": "unknown"}
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    expected = manifest.get("outputs", {}).get(input_path.name, {}).get("sha256")
    if expected != _sha256(input_path):
        raise ValueError("Assignment manifest does not match the saved input filename and hash.")
    fixtures = manifest.get("fixtures", {})
    return {
        "status": "supplied_manifest_hash_matched",
        "manifest_sha256": _sha256(manifest_path),
        "backend": manifest.get("backend", "unknown"),
        "synthetic_inputs": True
        if fixtures and all(value.get("synthetic") is True for value in fixtures.values())
        else "unknown",
        "assignment_software_version": manifest.get("scrfu_version", "unknown"),
        "rfu_provenance": manifest.get("rfu_provenance", "unknown"),
    }


def run(
    input_path: Path,
    outdir: Path,
    *,
    sample_order: list[str],
    donor: str,
    sample_col: str = "time",
    donor_col: str = "donor",
    chain: str = "TRB",
    qualification_col: str = "pass_thr",
    identity_cols: tuple[str, ...] = ("rfu_label",),
    assignment_manifest: Path | None = None,
    max_identities: int | None = 10,
) -> dict:
    """Prepare once, compose three views, and export complete quantitative results."""
    software = _installed_software()
    provenance = _assignment_provenance(input_path, assignment_manifest)
    rows = pd.read_csv(input_path, sep="\t", dtype=str, keep_default_na=False)
    required = {
        "cell_id",
        "input_row_id",
        "chain",
        "cdr3aa",
        "v_call",
        "rfu_label",
        sample_col,
        donor_col,
        qualification_col,
        *identity_cols,
    }
    if missing := required.difference(rows.columns):
        raise ValueError(f"Saved assignments lack required columns: {sorted(missing)}")
    record_ids = rows["input_row_id"]
    if record_ids.str.strip().eq("").any() or record_ids.duplicated().any():
        raise ValueError("Saved assignments require unique non-blank input_row_id values.")
    # An input visit remains observed even if no row survives saved qualification.
    # Never derive a design from sample_order or a donor/sample Cartesian product.
    for column in {donor_col, sample_col}:
        if rows[column].isna().any() or rows[column].str.strip().eq("").any():
            raise ValueError(f"Observed design requires non-blank {column!r} identifiers.")
    observed_design = rows[[donor_col, sample_col]].drop_duplicates().copy()
    design_audit = {
        "source": "distinct donor/sample pairs in original saved input before chain/qualification filtering",
        "donor_col": donor_col,
        "sample_col": sample_col,
        "observed_combinations": len(observed_design),
        "output": "observed_design.tsv",
    }
    # No inferred score threshold, productivity filter, primary chain, or reference.
    data = scrfu.tl.prepare_receptor_plot_data(
        rows,
        unit="cell",
        chain=chain,
        multi_chain="error",
        productive_only=False,
        qualified_only=True,
        qualification_col=qualification_col,
    )
    usage = scrfu.tl.prepare_rfu_vj_usage(data, groupby=donor_col)
    spectrum = scrfu.tl.prepare_rfu_cdr3_spectratype(data, groupby=donor_col)
    presence = scrfu.tl.prepare_rfu_longitudinal_presence(
        data,
        sample_col=sample_col,
        sample_order=sample_order,
        donor_col=donor_col,
        identity_cols=identity_cols,
        sample_metadata=observed_design,
    )
    if donor not in presence.matrices:
        raise ValueError("The display donor is absent after the declared filters.")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    software["matplotlib"] = matplotlib.__version__
    outdir.mkdir(parents=True, exist_ok=False)
    with plt.rc_context({"font.size": 9, "svg.fonttype": "none", "pdf.fonttype": 42}):
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), layout="constrained")
        scrfu.pl.rfu_vj_usage(usage, ax=axes[0], title="A  V usage by donor")
        scrfu.pl.rfu_cdr3_spectratype(spectrum, ax=axes[1], title="B  CDR3 lengths by donor")
        scrfu.pl.rfu_longitudinal_presence(
            presence,
            donor=donor,
            max_identities=max_identities,
            ax=axes[2],
            title=f"C  {donor}: observed identity presence",
        )
        axes[2].set_ylabel("Observed identity (display subset)")
        axes[2].tick_params(axis="x", labelrotation=0)
        title = {
            "mock": "Saved mock assignments",
            "rfu_repo": "Saved external-RFU assignments",
        }.get(provenance["backend"], "Saved assignments — backend unknown")
        if provenance["synthetic_inputs"] is True:
            title += " — synthetic inputs"
        else:
            title += " — input provenance unknown"
        fig.suptitle(title)
        fig.supxlabel(
            f"Reference policy: {presence.audit['reference_policy']['status']}. "
            "RFU presence is descriptive, not clonal persistence.\n"
            "V/J exports retain missing calls; display limits do not change denominators.",
            fontsize=8,
        )
        for extension in ("pdf", "svg", "png"):
            fig.savefig(outdir / f"saved_assignment_views.{extension}", dpi=180)
        plt.close(fig)

    def indexed(frame):
        return frame.rename_axis("group").reset_index()

    excluded = rows.loc[
        ~rows.input_row_id.isin(data.rows.input_row_id),
        ["input_row_id", "cell_id", "chain", qualification_col],
    ].copy()
    excluded["reason"] = "excluded by declared chain/saved-qualification selection"
    tables = {
        "observed_design.tsv": observed_design,
        "selection_exclusions.tsv": excluded,
        "vj_literal_pairs.tsv": usage.literal_pairs,
        "v_counts.tsv": indexed(usage.v_counts),
        "j_counts.tsv": indexed(usage.j_counts),
        "vj_denominators.tsv": indexed(usage.denominators.rename("denominator")),
        "spectratype_counts.tsv": indexed(spectrum.counts),
        "spectratype_bins.tsv": pd.DataFrame(
            {
                "bin": range(len(spectrum.bin_edges) - 1),
                "left": spectrum.bin_edges[:-1],
                "right": spectrum.bin_edges[1:],
            }
        ),
        "spectratype_denominators.tsv": indexed(
            pd.DataFrame(
                {
                    "input_denominator": spectrum.input_denominators,
                    "valid_denominator": spectrum.denominators,
                }
            )
        ),
        "spectratype_exclusions.tsv": indexed(spectrum.excluded),
        "presence_denominators.tsv": presence.denominators.rename_axis("donor").reset_index(),
        "presence_observed_samples.tsv": presence.observed.rename_axis("donor").reset_index(),
        "presence_flows.tsv": presence.presence_flows,
    }
    # JSON arrays preserve compound tuples, including delimiters inside identifiers.
    # Empty counts denote unavailable visits, distinguished by the observed table.
    values = []
    for donor_id, matrix in presence.matrices.items():
        for identity, row in matrix.iterrows():
            for sample, count in row.items():
                values.append(
                    {
                        "donor": donor_id,
                        "identity_json": json.dumps(list(identity)),
                        "sample": sample,
                        "count": count,
                    }
                )
    tables["presence_counts.tsv"] = pd.DataFrame(
        values, columns=["donor", "identity_json", "sample", "count"]
    )
    outputs = {}
    for name, table in tables.items():
        table.to_csv(outdir / name, sep="\t", index=False)
        outputs[name] = {"sha256": _sha256(outdir / name), "rows": len(table)}
    audits = {
        "observation_design": design_audit,
        "preparation": data.audit,
        "vj_usage": usage.audit,
        "spectratype": spectrum.audit,
        "longitudinal_presence": presence.audit,
    }
    (outdir / "audits.json").write_text(json.dumps(audits, indent=2, allow_nan=False) + "\n")
    for name in [
        "audits.json",
        *[f"saved_assignment_views.{ext}" for ext in ("pdf", "svg", "png")],
    ]:
        outputs[name] = {"sha256": _sha256(outdir / name)}
    manifest = {
        "schema_version": 1,
        "software": software,
        "example_sha256": _sha256(Path(__file__)),
        "input": {"filename": input_path.name, "sha256": _sha256(input_path)},
        "assignment_provenance": provenance,
        "unit": data.unit,
        "identity_cols": list(presence.identity_cols),
        "identity_encoding": "JSON array, in identity_cols order; TSV identifiers read as strings",
        "filters": {
            k: data.audit[k]
            for k in (
                "chain",
                "multi_chain",
                "productive_only",
                "qualified_only",
                "qualification_col",
            )
        },
        "reference_policy": presence.audit["reference_policy"],
        "observation_design": design_audit,
        "display": {"donor": donor, "max_identities": max_identities},
        "sample_order": list(presence.sample_order),
        "assignment_executed": False,
        "outputs": outputs,
    }
    (outdir / "figure_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--assignment-manifest", type=Path)
    parser.add_argument("--sample-col", default="time")
    parser.add_argument("--sample-order", nargs="+", required=True)
    parser.add_argument("--donor-col", default="donor")
    parser.add_argument("--donor", required=True)
    parser.add_argument("--chain", default="TRB")
    parser.add_argument("--qualification-col", default="pass_thr")
    parser.add_argument("--identity-cols", nargs="+", default=["rfu_label"])
    parser.add_argument("--max-identities", type=int, default=10)
    args = parser.parse_args()
    run(
        args.input,
        args.outdir,
        sample_order=args.sample_order,
        donor=args.donor,
        sample_col=args.sample_col,
        donor_col=args.donor_col,
        chain=args.chain,
        qualification_col=args.qualification_col,
        identity_cols=tuple(args.identity_cols),
        assignment_manifest=args.assignment_manifest,
        max_identities=args.max_identities,
    )


if __name__ == "__main__":
    main()
