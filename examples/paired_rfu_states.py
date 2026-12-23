"""Illustrate two-state concentration with invented qualified receptor labels."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
from matplotlib import pyplot as plt

import scrfu


def example() -> ad.AnnData:
    """Create five RFUs with equal, different or disjoint donor support."""
    rows = []
    for i, (a, b, offset) in enumerate(
        [(1, 7, 0), (1, 1, 0), (4, 1, 1), (3, 5, 0), (2, 4, 3)], start=1
    ):
        for state, leader, shift in [("Naive CD8", a, 0), ("Memory CD8", b, offset)]:
            for j in range(3):
                row = (f"D{j + shift}", f"RFU{i}", state, f"fiction-{i}-{state}-{j}")
                rows.extend([row] * (leader if j == 0 else 1))
        rows.append(("D1", f"RFU{i}", "Other", f"fiction-{i}-other"))
    frame = pd.DataFrame(rows, columns=["donor", "rfu", "state", "cdr3_nt"])
    frame.index = [f"toy-{n}" for n in range(len(frame))]
    return ad.AnnData(
        obs=frame.assign(TRBV="V1", TRBJ="J1", reference_id="synthetic", pass_thr=True)
    )


def main(outdir: Path) -> None:
    if not Path(scrfu.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()):
        raise RuntimeError("Install scRFU non-editably before running this example.")
    outdir.mkdir(parents=True, exist_ok=False)
    a = example()
    scrfu.tl.rfu_state_comparison(a, states=("Naive CD8", "Memory CD8"))
    a.write_h5ad(outdir / "synthetic.h5ad")
    b = ad.read_h5ad(outdir / "synthetic.h5ad")
    result = b.uns["scrfu_state_comparison"]
    for field in ["counts", "pairs"]:
        result[field].to_csv(outdir / f"{field}.tsv", sep="\t", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(10, 6.0))
    fig.subplots_adjust(left=0.085, right=0.98, top=0.80, bottom=0.13, wspace=0.27)
    for ax, rule in zip(axes, ["eligible", "same_donor_set"], strict=True):
        scrfu.pl.rfu_state_comparison(b, match=rule, ax=ax)
        subtitle = "All eligible RFUs" if rule == "eligible" else "Identical donor sets"
        ax.set_title(subtitle + "\n" + ax.get_title().splitlines()[-1], size=11, pad=10)
    fig.suptitle(
        "Leading donor-specific TCRβ identity share in each state · synthetic example", y=0.96
    )
    with plt.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"}):
        for extension in ("pdf", "svg", "png"):
            fig.savefig(outdir / f"paired_states.{extension}", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    main(parser.parse_args().outdir)
