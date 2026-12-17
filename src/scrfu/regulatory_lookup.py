"""Bounded-memory selection from explicitly described local QTL files."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import warnings
from collections.abc import Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ._version import __version__
from .regulatory import _build, _ordered, normalize_regulatory_variants

_TARGETS = {"eqtl": "gene", "caqtl": "peak", "gwas": "trait"}
_PREFIX = "lookup_input_"


@dataclass(frozen=True)
class RegulatoryEvidenceSource:
    """Explicit local source schema; no build, allele or significance guessing.

    column_map maps source names to canonical names. Mapped ref/alt columns
    already denote genomic REF/ALT. allele_order describes only the two alleles
    in a CHROM:POS:first:second variant_id. Custom source syntaxes must first be
    adapted explicitly, e.g. with the existing Matos adapter.
    Empty strings are missing by default; literal 'NA' identifiers are preserved.
    declared_coverage is caller-supplied JSON metadata, not a tested-variant claim.
    """

    path: str | Path
    layer: str
    format: str
    genome_build: str
    source: str
    allele_order: str
    release: str | None = None
    context: str | None = None
    column_map: Mapping[str, str] = field(default_factory=dict)
    na_values: tuple[str, ...] = ("",)
    boolean_columns: tuple[str, ...] = ()
    declared_coverage: Mapping[str, Any] | None = None
    expected_sha256: str | None = None


@dataclass(frozen=True)
class RegulatoryLookupResult:
    """Selected tables, per-file access/coverage, aggregate QC and candidate status.

    Tables preserve duplicate rows and literal source identifiers in
    lookup_input_* columns. Unselected records are counted, not retained in
    memory. Full-set credible overlaps are disabled on the integration route.
    """

    tables: dict[str, pd.DataFrame]
    coverage: pd.DataFrame
    qc: pd.DataFrame
    candidates: pd.DataFrame
    provenance: dict[str, Any]

    def as_triangulation_inputs(self) -> dict[str, Any]:
        """Return kwargs for ``regulatory_triangulation(rfu_qtl, **kwargs)``.

        Preserve lookup audit and incomplete credible-set status. Entirely
        unavailable layers are passed as None, not as observed empty evidence.
        Save provenance separately when exporting tables; attrs alone are not
        a durable transport across arbitrary file formats or operations.
        """
        policies = {audit["allow_allele_reversal"] for audit in self.provenance["layers"].values()}
        if len(policies) != 1:
            raise ValueError("Lookup layers must share an explicit allele reversal policy")
        inputs: dict[str, Any] = {"input_metadata": {}, "allow_allele_reversal": policies.pop()}
        for layer, table in self.tables.items():
            audit = deepcopy(self.provenance["layers"][layer])
            inputs[layer] = table.copy(deep=True) if audit["accessed_files"] else None
            inputs["input_metadata"][layer] = {"regulatory_lookup": audit}
        return inputs


def _checksum(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parquet_backend():
    try:
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise ImportError("Parquet lookup requires the optional scrfu[parquet] extra") from exc
    return pq


def _batches(spec: RegulatoryEvidenceSource, path: Path, chunksize: int | None):
    if spec.format == "parquet":
        pq = _parquet_backend()
        with pq.ParquetFile(path) as reader:
            names = reader.schema_arrow.names
            if len(names) != len(set(names)):
                raise ValueError("Duplicate source column names")
            if chunksize is None or reader.metadata.num_rows == 0:
                yield reader.read().to_pandas()
            else:
                for batch in reader.iter_batches(batch_size=chunksize):
                    yield batch.to_pandas()
        return
    separator = "\t" if spec.format == "tsv" else ","
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        names = next(csv.reader(handle, delimiter=separator), [])
    if not names or len(names) != len(set(names)):
        raise ValueError("Source requires a header with unique column names")
    options = dict(
        sep=separator,
        dtype=object,
        keep_default_na=False,
        na_values=list(spec.na_values),
        chunksize=chunksize,
        engine="python",
        index_col=False,
        on_bad_lines="error",
    )
    # The C parser can silently truncate surplus fields across chunk boundaries.
    # The Python parser checks each batch consistently; both modes use it.
    # pandas may otherwise infer an index or truncate surplus fields when a
    # header has fewer fields than the data. Fail rather than lose source data.
    with warnings.catch_warnings():
        warnings.simplefilter("error", pd.errors.ParserWarning)
        try:
            if chunksize is None:
                yield pd.read_csv(path, **options)
            else:
                with pd.read_csv(path, **options) as reader:
                    yield from reader
        except (pd.errors.ParserWarning, pd.errors.ParserError) as exc:
            raise ValueError(f"{path}: source header/record field mismatch: {exc}") from exc


def _adapt(frame: pd.DataFrame, spec: RegulatoryEvidenceSource) -> pd.DataFrame:
    if any(str(name).startswith(_PREFIX) for name in frame):
        raise ValueError(f"Source columns cannot use reserved prefix {_PREFIX!r}")
    missing = set(spec.column_map) - set(frame)
    if missing:
        raise ValueError(f"Mapped source columns absent: {sorted(missing)}")
    mapped = frame.rename(columns=dict(spec.column_map)).copy()
    if spec.na_values:
        mapped = mapped.mask(mapped.isin(spec.na_values))
    if not mapped.columns.is_unique:
        raise ValueError("column_map creates duplicate canonical columns")
    # Preserve identifier bytes/types before canonical normalization strips or
    # normalizes them. Other source metadata remains present without inference.
    for column in dict.fromkeys(
        (
            "variant_id",
            "rsid",
            _TARGETS[spec.layer],
            "source",
            "release",
            "context",
            "credible_set_id",
            "locus_id",
            *spec.boolean_columns,
        )
    ):
        if column in mapped:
            mapped[f"{_PREFIX}{column}"] = mapped[column].copy()
    for column in spec.boolean_columns:
        if column not in mapped:
            raise ValueError(f"Declared Boolean column {column!r} is absent")
        values = []
        for value in mapped[column]:
            if pd.isna(value):
                values.append(pd.NA)
            elif isinstance(value, (bool, np.bool_)):
                values.append(bool(value))
            elif isinstance(value, str) and value.lower() in {"true", "false", "1", "0"}:
                values.append(value.lower() in {"true", "1"})
            else:
                raise ValueError(f"{column}: Boolean metadata requires true/false/1/0 or missing")
        mapped[column] = pd.array(values, dtype="boolean")
    if spec.allele_order == "alt-ref" and "variant_id" in mapped:

        def reverse(value):
            if not isinstance(value, str) or len(value.strip().split(":")) != 4:
                return value
            chrom, pos, alt, ref = value.strip().split(":")
            return f"{chrom}:{pos}:{ref}:{alt}"

        mapped["variant_id"] = mapped.variant_id.map(reverse)
    if spec.context is not None:
        mapped["context"] = (
            mapped["context"].fillna(spec.context) if "context" in mapped else spec.context
        )
    return normalize_regulatory_variants(
        mapped,
        layer=spec.layer,
        genome_build=spec.genome_build,
        source=spec.source,
        release=spec.release,
    )


def _candidate_keys(candidates: pd.DataFrame | Sequence[str], genome_build: str | None):
    if isinstance(candidates, pd.DataFrame):
        frame = candidates.copy(deep=True)
        if not frame.columns.is_unique:
            raise ValueError("Candidate columns must be unique")
        if "variant_key" in frame:
            # The declared canonical key is authoritative; retained coordinates
            # are still checked for conflicts by the shared normalizer.
            frame["variant_id"] = frame.variant_key.where(
                frame.variant_key.notna(), frame.get("variant_id", None)
            )
        keep = [
            c
            for c in ("genome_build", "variant_id", "rsid", "chromosome", "position", "ref", "alt")
            if c in frame
        ]
        frame = frame[keep]
    else:
        if isinstance(candidates, (str, bytes)) or genome_build is None:
            raise ValueError("Canonical key sequences require explicit candidate_genome_build")
        frame = pd.DataFrame({"variant_id": list(candidates)})
    frame["rfu_label"], frame["source"] = "candidate_key", "candidate_key_validation"
    normalized = normalize_regulatory_variants(frame, layer="rfu_qtl", genome_build=genome_build)
    builds = set(normalized.genome_build.dropna())
    if genome_build is not None:
        builds.add(_build(genome_build))
    if len(builds) != 1 or None in builds:
        raise ValueError(
            "Candidates require exactly one explicit genome build; run separate builds separately"
        )
    unresolved = int(normalized.variant_key.isna().sum())
    keys = sorted(set(normalized.variant_key.dropna()))
    return next(iter(builds)), keys, unresolved, len(normalized)


def lookup_regulatory_evidence(
    sources: Sequence[RegulatoryEvidenceSource],
    candidates: pd.DataFrame | Sequence[str],
    *,
    candidate_genome_build: str | None = None,
    chunksize: int | None = 100_000,
    allow_allele_reversal: bool = False,
    missing_files: str = "raise",
) -> RegulatoryLookupResult:
    """Select exact ordered candidate variants from validated local source batches.

    TSV/CSV (including gzip) are core; Parquet needs an optional dependency.
    Every accessed source row undergoes canonical validation, including rows
    outside the candidate set. Invalid source rows abort with file/batch scope;
    unresolved rows and resolved nonmatches remain explicit aggregate QC counts.
    No significance or RFU-reference correspondence is inferred. Reversal lookup
    is opt-in and does not change source allele/effect orientation.

    None chunksize is the full-table control, with identical checksums,
    validation and selection. Memory otherwise scales with a batch plus selected
    output, not all unselected rows. missing_files='record' explicitly records
    unavailable sources. A not-found candidate is never a negative QTL test.
    Selected rows do not establish complete credible-set membership.
    """
    if chunksize is not None and (
        isinstance(chunksize, bool) or not isinstance(chunksize, int) or chunksize < 1
    ):
        raise ValueError("chunksize must be a positive integer or None")
    if missing_files not in {"raise", "record"}:
        raise ValueError("missing_files must be 'raise' or 'record'")
    if not isinstance(allow_allele_reversal, bool):
        raise ValueError("allow_allele_reversal must be Boolean")
    sources = list(sources)
    for spec in sources:
        if isinstance(spec, RegulatoryEvidenceSource) and spec.format == "parquet":
            _parquet_backend()
    build, keys, candidate_unresolved, candidate_rows = _candidate_keys(
        candidates, candidate_genome_build
    )
    if not sources:
        raise ValueError("At least one explicit local source is required")
    paths = []
    for spec in sources:
        if not isinstance(spec, RegulatoryEvidenceSource):
            raise TypeError("sources must contain RegulatoryEvidenceSource objects")
        if spec.layer not in _TARGETS or spec.format not in {"csv", "tsv", "parquet"}:
            raise ValueError("Specify eqtl/caqtl/gwas and csv/tsv/parquet explicitly")
        if spec.allele_order not in {"ref-alt", "alt-ref"}:
            raise ValueError("Explicit allele_order must be 'ref-alt' or 'alt-ref'")
        if _build(spec.genome_build) != build:
            raise ValueError("Source and candidate genome builds differ; no implicit liftover")
        if not isinstance(spec.source, str) or not spec.source.strip():
            raise ValueError("A nonempty source name is required")
        if "://" in str(spec.path):
            raise ValueError("Only local files are supported")
        json.dumps(spec.declared_coverage, allow_nan=False)
        paths.append(Path(spec.path).expanduser().resolve())
    if len(set(paths)) != len(paths):
        raise ValueError("Repeated source paths would count the same file twice")
    exact = set(keys)
    reverse_map = {":".join((c, p, a, r)): key for key in keys for c, p, r, a in [key.split(":")]}
    wanted = exact | set(reverse_map) if allow_allele_reversal else exact
    retained, templates, found, coverage, qc = {}, {}, {}, [], []
    for spec, path in sorted(zip(sources, paths, strict=True), key=lambda item: str(item[1])):
        retained.setdefault(spec.layer, [])
        found.setdefault(spec.layer, set())
        entry = {
            "file": str(path),
            "layer": spec.layer,
            "format": spec.format,
            "genome_build": build,
            "source": spec.source,
            "release": spec.release,
            "context": spec.context,
            "allele_order": spec.allele_order,
            "column_map": dict(spec.column_map),
            "na_values": list(spec.na_values),
            "boolean_columns": list(spec.boolean_columns),
            "declared_coverage": deepcopy(spec.declared_coverage),
            "coverage_status": "unknown"
            if spec.declared_coverage is None
            else "declared_not_verified",
            "access_status": "unavailable",
            "sha256": None,
            "bytes": None,
            "rows_scanned": None,
            "selected_rows": None,
            "unresolved_rows": None,
            "resolved_not_selected_rows": None,
            "validation_scope": "not_accessed",
        }
        if not path.is_file():
            if missing_files == "raise":
                raise FileNotFoundError(path)
            coverage.append(entry)
            qc.append(
                {
                    "file": str(path),
                    "layer": spec.layer,
                    "reason": "unavailable_source",
                    "rows": None,
                }
            )
            continue
        before = path.stat()
        digest = _checksum(path)
        if spec.expected_sha256 is not None and digest != spec.expected_sha256:
            raise ValueError(f"SHA256 mismatch for {path}")
        scanned = selected = unresolved = 0
        for frame in _batches(spec, path, chunksize):
            try:
                normalized = _adapt(frame, spec)
            except (ValueError, TypeError) as exc:
                raise ValueError(
                    f"{path}: validation failed in source rows {scanned + 1}..{scanned + len(frame)}: {exc}"
                ) from exc
            templates[spec.layer] = normalized.iloc[:0]
            scanned += len(frame)
            unresolved += int(normalized.variant_key.isna().sum())
            selected_frame = normalized.loc[normalized.variant_key.isin(wanted)].copy()
            selected += len(selected_frame)
            found[spec.layer].update(selected_frame.variant_key)
            if len(selected_frame):
                retained[spec.layer].append(selected_frame)
        after = path.stat()
        if (before.st_ino, before.st_size, before.st_mtime_ns) != (
            after.st_ino,
            after.st_size,
            after.st_mtime_ns,
        ):
            raise RuntimeError(f"Source changed during checksum/scan: {path}")
        entry.update(
            access_status="accessed",
            sha256=digest,
            bytes=before.st_size,
            rows_scanned=scanned,
            selected_rows=selected,
            unresolved_rows=unresolved,
            resolved_not_selected_rows=scanned - selected - unresolved,
            validation_scope="all_accessed_rows",
        )
        coverage.append(entry)
        for reason, count in (
            ("selected", selected),
            ("unresolved_variant_identity", unresolved),
            ("resolved_not_selected", scanned - selected - unresolved),
        ):
            qc.append({"file": str(path), "layer": spec.layer, "reason": reason, "rows": count})
    tables, layer_audits, candidate_status = {}, {}, []
    for layer in sorted(retained):
        files = [row for row in coverage if row["layer"] == layer]
        accessed = sum(row["access_status"] == "accessed" for row in files)
        audit = {
            "schema_version": 1,
            "method": "selective_local_regulatory_lookup",
            "layer": layer,
            "genome_build": build,
            "files": files,
            "requested_files": len(files),
            "accessed_files": accessed,
            "rows_scanned": sum(row["rows_scanned"] or 0 for row in files),
            "selected_rows": sum(row["selected_rows"] or 0 for row in files),
            "source_access_complete": accessed == len(files),
            "validation_scope": "all_accessed_rows_only",
            "credible_set_membership_complete": False,
            "allow_allele_reversal": allow_allele_reversal,
            "candidate_keys": keys,
        }
        table = (
            _ordered(pd.concat(retained[layer], ignore_index=True))
            if retained[layer]
            else templates.get(
                layer, normalize_regulatory_variants(pd.DataFrame(), layer=layer)
            ).copy()
        )
        table.attrs["scrfu_regulatory_lookup"] = deepcopy(audit)
        tables[layer], layer_audits[layer] = table, audit
        for key in keys:
            c, pos, ref, alt = key.split(":")
            reversed_key = f"{c}:{pos}:{alt}:{ref}"
            found_exact = key in found[layer]
            found_reversed = allow_allele_reversal and reversed_key in found[layer]
            candidate_status.append(
                {
                    "layer": layer,
                    "genome_build": build,
                    "variant_key": key,
                    "found_exact": found_exact,
                    "found_reversed": found_reversed,
                    "status": "found"
                    if found_exact or found_reversed
                    else "not_found_in_accessed_sources"
                    if accessed
                    else "source_unavailable",
                    "source_access_complete": accessed == len(files),
                }
            )
    coverage_table = pd.DataFrame(coverage)
    for column in (
        "bytes",
        "rows_scanned",
        "selected_rows",
        "unresolved_rows",
        "resolved_not_selected_rows",
    ):
        coverage_table[column] = coverage_table[column].astype("Int64")
    qc_table = pd.DataFrame(qc)
    qc_table["rows"] = qc_table.rows.astype("Int64")
    provenance = {
        "schema_version": 1,
        "scrfu_version": __version__,
        "method": "selective_local_regulatory_lookup",
        "chunksize": chunksize,
        "missing_files": missing_files,
        "candidate_input_rows": candidate_rows,
        "unresolved_candidate_rows": candidate_unresolved,
        "unique_resolved_candidates": len(keys),
        "layers": layer_audits,
        "validation_scope": "all_accessed_rows; unavailable files not validated",
        "selection_definition": "ordered canonical variant keys, including build; optional explicit reversed pairs",
        "absence_definition": "not found in accessed inputs; neither negative association nor evidence of testing",
        "credible_set_membership_complete": False,
        "significance_filter": None,
    }
    return RegulatoryLookupResult(
        tables,
        coverage_table,
        qc_table,
        pd.DataFrame(
            candidate_status,
            columns=[
                "layer",
                "genome_build",
                "variant_key",
                "found_exact",
                "found_reversed",
                "status",
                "source_access_complete",
            ],
        ),
        provenance,
    )
