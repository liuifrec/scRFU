"""Compare synthetic B-cell isotype fractions by cell and by external lineage.

The invented donor has one paired profile. Lineage A occurs at both endpoints.
B occurs only at baseline and C only at follow-up. Missing isotypes count in
the denominator. These descriptive differences do not infer class switching.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

import scrfu
from scrfu import alfu
from scrfu.alfu_isotype import summarize_alfu_isotype_changes


def synthetic_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Create invented chain metadata, a cell roster and an independent visit registry."""
    donor = "synthetic"
    visits = pd.DataFrame(
        {
            "donor": donor,
            "visit": ["baseline", "heavy_only", "unavailable", "followup"],
            "order": [0, 1, 2, 3],
            "observed": [True, True, False, True],
        }
    )
    roster, chains = [], []
    for visit, lineage, call, count in [
        ("baseline", "A", "IGHM", 3),
        ("baseline", "B", "IGHG1", 1),
        ("heavy_only", "A", "IGHM", 1),
        ("followup", "A", "IGHM", 1),
        ("followup", "A", None, 1),
        ("followup", "C", "IGHG1", 3),
    ]:
        for _ in range(count):
            cell = dict(donor=donor, visit=visit, cell_id=f"toy-{len(roster)}")
            roster.append(cell)
            loci = ["IGH"] if visit == "heavy_only" else ["IGH", "IGK"]
            for locus in loci:
                chains.append(
                    dict(
                        **cell,
                        sequence_id=locus,
                        locus=locus,
                        productive=True,
                        v_call=locus + "V1-1",
                        j_call=locus + "J1",
                        junction_aa_length=12,
                        lineage_id=lineage if locus == "IGH" else None,
                        c_call=call if locus == "IGH" else None,
                    )
                )
    return pd.DataFrame(chains), pd.DataFrame(roster), visits


def run(outdir: Path) -> None:
    """Save complete denominators, interval accounting and an audit for the example."""
    chains, roster, visits = synthetic_inputs()
    cells = alfu.prepare_alfu_cells(chains, roster, namespace="synthetic paired B cells v1")
    # One donor by design. This in-sample catalog does not measure transfer.
    reference = alfu.fit_alfu_reference(cells, min_donors=1)
    assigned = alfu.apply_alfu_reference(cells, reference)
    result = summarize_alfu_isotype_changes(assigned, visits, reference)

    outdir.mkdir(parents=True, exist_ok=False)
    for name in ("coverage", "composition", "changes"):
        getattr(result, name).to_csv(outdir / f"{name}.tsv", sep="\t", index=False)
    manifest = {
        "synthetic": True,
        "scrfu": scrfu.__version__,
        "min_donors": 1,
        "audit": result.audit,
        "files": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(outdir.glob("*.tsv"))
        },
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")

    # Each lineage contributes one vote split among all its observed isotypes.
    igm = result.changes.query(
        "scope == 'all_assigned' and status == 'decomposable' and isotype == 'IgM'"
    )
    print("Synthetic IgM fractions among assigned B cells and equally weighted lineages")
    print(
        igm[["counting_unit", "before_fraction", "after_fraction", "total_change"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    run(parser.parse_args().outdir)
