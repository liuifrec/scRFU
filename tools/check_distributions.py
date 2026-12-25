"""CI gate: separate clean wheel/sdist installs, checked outside the repository."""

from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from email import policy
from email.parser import BytesParser
from pathlib import Path


def _check_metadata(payload: bytes, root: Path, version: str) -> None:
    metadata = BytesParser(policy=policy.default).parsebytes(payload)
    assert metadata["Name"] == "scrfu"
    assert metadata["Version"] == version
    assert metadata["License-Expression"] == "MIT"
    assert metadata.get_all("License-File") == ["LICENSE"]
    assert metadata["Description-Content-Type"].startswith("text/markdown")
    description = metadata.get_payload(decode=True).decode("utf-8")
    assert (
        description.strip().splitlines()
        == (root / "PYPI.md").read_text(encoding="utf-8").strip().splitlines()
    )


def main():
    root = Path(__file__).resolve().parents[1]
    version = next(
        line.split(maxsplit=1)[1]
        for line in (root / "CITATION.cff").read_text(encoding="utf-8").splitlines()
        if line.startswith("version: ")
    )
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)
    for pattern in ["*.whl", "*.tar.gz"]:
        artifacts = list((root / "dist").glob(pattern))
        if len(artifacts) != 1:
            raise RuntimeError(f"Expected exactly one {pattern} artifact, found {artifacts}")
        artifact = artifacts[0]
        if artifact.suffix == ".whl":
            with zipfile.ZipFile(artifact) as archive:
                members = archive.namelist()
                info = f"scrfu-{version}.dist-info"
                _check_metadata(archive.read(f"{info}/METADATA"), root, version)
                assert archive.read(f"{info}/licenses/LICENSE") == (root / "LICENSE").read_bytes()
            assert "scrfu/resources/run_rfu_repo.R" in members
            assert "scrfu/data/tutorial_receptors.tsv" in members
        else:
            with tarfile.open(artifact) as archive:
                members = [name.partition("/")[2] for name in archive.getnames()]
                _check_metadata(
                    archive.extractfile(f"scrfu-{version}/PKG-INFO").read(), root, version
                )
                for filename in ("PYPI.md", "LICENSE"):
                    assert (
                        archive.extractfile(f"scrfu-{version}/{filename}").read()
                        == (root / filename).read_bytes()
                    )
                for relative in [
                    "examples/public_scverse.ipynb",
                    "examples/application_gallery.ipynb",
                    "examples/regulatory_qtl.ipynb",
                ]:
                    reader_name = next(
                        name for name in archive.getnames() if name.endswith("/" + relative)
                    )
                    notebook = json.loads(archive.extractfile(reader_name).read())
                    assert all(
                        not cell.get("outputs")
                        and cell.get("execution_count") is None
                        and not cell.get("attachments")
                        for cell in notebook["cells"]
                    ), "Public notebooks must contain code/prose only, no executed outputs."
            assert "src/scrfu/resources/run_rfu_repo.R" in members
            assert "tools/run_installed_tests.py" in members
        forbidden = ("manuscript/", "notebooks/", ".scrfu/", "results/")
        assert not any(
            name.startswith(forbidden)
            or name.lower().endswith((".rdata", ".rds", ".h5ad", ".h5mu"))
            or (
                name.endswith(".ipynb")
                and name
                not in {
                    "examples/public_scverse.ipynb",
                    "examples/application_gallery.ipynb",
                    "examples/regulatory_qtl.ipynb",
                }
            )
            for name in members
        )
        with tempfile.TemporaryDirectory(prefix="scrfu-installed-") as temporary:
            stage = Path(temporary)
            subprocess.run([sys.executable, "-m", "venv", str(stage / "venv")], check=True)
            python = stage / "venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
            subprocess.run(
                [str(python), "-m", "pip", "install", str(artifacts[0])], check=True, env=env
            )
            outside = stage / "outside"
            outside.mkdir()
            shutil.copy2(root / "tools/verify_installed.py", outside / "verify_installed.py")
            subprocess.run(
                [
                    str(python),
                    "verify_installed.py",
                    "--source-root",
                    str(root),
                    "--require-core-only",
                ],
                cwd=outside,
                env=env,
                check=True,
            )
            subprocess.run([str(python), "-m", "pip", "check"], check=True, env=env)
            shutil.copy2(root / "examples/alfu_isotype_changes.py", outside)
            subprocess.run(
                [str(python), "alfu_isotype_changes.py", "--outdir", "synthetic-isotypes"],
                cwd=outside,
                env=env,
                check=True,
            )
            shutil.copy2(root / "examples/matched_rfu_states.py", outside)
            subprocess.run([str(python), "matched_rfu_states.py"], cwd=outside, env=env, check=True)
            # Upgrade only the optional plotting extra after proving core isolation.
            subprocess.run(
                [str(python), "-m", "pip", "install", f"scrfu[plotting] @ {artifact.as_uri()}"],
                check=True,
                env=env,
            )
            shutil.copy2(root / "examples/vdj_plotting.py", outside / "vdj_plotting.py")
            subprocess.run(
                [str(python), "vdj_plotting.py", "--outdir", "gallery"],
                cwd=outside,
                env=env,
                check=True,
            )
            shutil.copy2(
                root / "examples/plot_saved_assignments.py", outside / "plot_saved_assignments.py"
            )
            subprocess.run(
                [
                    str(python),
                    "plot_saved_assignments.py",
                    "--input",
                    "synthetic/assigned_receptors.tsv",
                    "--assignment-manifest",
                    "synthetic/run_manifest.json",
                    "--outdir",
                    "saved-views",
                    "--sample-order",
                    "0",
                    "1",
                    "--donor",
                    "d1",
                ],
                cwd=outside,
                env=env,
                check=True,
            )
            shutil.copy2(root / "examples/paired_rfu_states.py", outside / "paired_rfu_states.py")
            subprocess.run(
                [str(python), "paired_rfu_states.py", "--outdir", "paired-state-review"],
                cwd=outside,
                env=env,
                check=True,
            )
            # The synthetic comparison is exported from the reloaded H5AD.
            with (outside / "paired-state-review/counts.tsv").open(newline="") as table:
                counts = {row["match"]: row for row in csv.DictReader(table, delimiter="\t")}
            assert int(counts["eligible"]["n_rfus"]) == 5
            assert int(counts["equal_donor_counts"]["n_rfus"]) == 5
            same = counts["same_donor_set"]
            assert int(same["n_rfus"]) == 3
            assert int(same["forced_tie_one_cell_per_donor"]) == 1
            shutil.copy2(root / "examples/umap_composition.py", outside / "umap_composition.py")
            subprocess.run(
                [str(python), "umap_composition.py", "--outdir", "umap-review"],
                cwd=outside,
                env=env,
                check=True,
            )
            shutil.copy2(root / "examples/publication_panels.py", outside / "publication_panels.py")
            subprocess.run(
                [str(python), "publication_panels.py", "--outdir", "publication-review"],
                cwd=outside,
                env=env,
                check=True,
            )
            shutil.copy2(root / "examples/regulatory_overlap.py", outside / "regulatory_overlap.py")
            subprocess.run(
                [str(python), "regulatory_overlap.py", "--outdir", "regulatory-review"],
                cwd=outside,
                env=env,
                check=True,
            )
            shutil.copy2(
                root / "examples/regulatory_local_files.py", outside / "regulatory_local_files.py"
            )
            subprocess.run(
                [str(python), "regulatory_local_files.py", "--outdir", "regulatory-local-review"],
                cwd=outside,
                env=env,
                check=True,
            )
            shutil.copy2(
                root / "examples/regulatory_counting_units.py",
                outside / "regulatory_counting_units.py",
            )
            subprocess.run(
                [str(python), "regulatory_counting_units.py", "--outdir", "regulatory-unit-review"],
                cwd=outside,
                env=env,
                check=True,
            )
            subprocess.run(
                [
                    str(python),
                    "-c",
                    "import importlib.util; assert all(importlib.util.find_spec(x) is None for x in ['scirpy', 'scanpy', 'mudata', 'networkx', 'logomaker'])",
                ],
                cwd=outside,
                env=env,
                check=True,
            )
            subprocess.run([str(python), "-m", "pip", "check"], check=True, env=env)
            subprocess.run(
                [str(python), "-m", "pip", "install", f"scrfu[parquet] @ {artifact.as_uri()}"],
                check=True,
                env=env,
            )
            subprocess.run(
                [
                    str(python),
                    "-c",
                    "import pandas as pd; import scrfu; pd.read_csv('regulatory-evidence.tsv', sep='\\t').to_parquet('regulatory-evidence.parquet', index=False); source = scrfu.tl.RegulatoryEvidenceSource('regulatory-evidence.parquet', 'eqtl', 'parquet', 'GRCh38', 'synthetic', 'ref-alt'); result = scrfu.tl.lookup_regulatory_evidence([source], ['1:10:A:G'], candidate_genome_build='GRCh38'); assert len(result.tables['eqtl']) == 1",
                ],
                cwd=outside,
                env=env,
                check=True,
            )
            subprocess.run([str(python), "-m", "pip", "check"], check=True, env=env)
            print(
                f"PASS: {artifact.name}: core-only then plotting-extra gallery, saved-assignment, UMAP, paired-state, synthetic publication-panel and local-regulatory/counting-unit examples outside checkout; optional Parquet lookup",
                flush=True,
            )


if __name__ == "__main__":
    main()
