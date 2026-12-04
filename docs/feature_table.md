# Feature Comparison

This table compares the original upstream RFU workflow with scRFU. scRFU
depends on the upstream RFU method for RFU assignment and does not replace it.
See the [source-checked contribution summary](software_contribution.md) for the
distinction between existing upstream capabilities, scverse interoperability and
scRFU additions. This table is not a performance or biological-validation claim.

| Feature | Upstream RFU R workflow | scRFU |
| --- | --- | --- |
| RFU algorithm | Original RFU algorithm and atlas | Uses upstream RFU for assignment |
| Requires external RFU files | Yes | Yes, via `rfu_dir` |
| AnnData integration | Not the primary interface | Yes |
| scirpy/AIRR extraction | Not the primary interface | Yes, AnnData/scirpy-style AIRR input |
| Per-cell RFU annotation | RFU output can be mapped externally | Native chain results in `obsm['scrfu']`; opt-in cell summaries in AIRR `.obs`; legacy attachment retained |
| Group-level RFU matrix | Repertoire-level assignment/normalization and comparison functions already exist | Explicit Python group/weight/denominator interfaces |
| Plotting | RFU-specific workflow outputs | Lightweight matplotlib helpers |
| Export | RFU workflow outputs | Group-by-RFU matrix export |
| Provenance tracking | External workflow dependent | Stored in `adata.uns["scrfu"]` |
| Synthetic demo | Not the primary package focus | Yes, CI-safe synthetic demo |
| Real-data workflow template | User-managed workflow | Yes, user-provided input paths |
