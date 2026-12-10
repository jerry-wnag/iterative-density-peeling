# Third-party dependencies and data sources

[简体中文](third-party.md) | **English**

The root MIT License was already present when the user created the repository and is retained unchanged. It does not replace the separate terms governing third-party code, data, or publications.

## Runtime dependencies

The frozen core depends only on NumPy, SciPy, and the Python standard library. Users install those libraries separately; their implementations are not copied into the repository. The installation configuration also uses setuptools for building.

Optional research scripts call projects including pandas, scikit-learn, Matplotlib, DADApy, and FINCH. The repository retains project-side configuration, scoring, and calling scripts, without bundling those libraries' source or installation directories. The pinned DADApy commit, paper reference, and duplicate-coordinate handling are documented in its [protocol](../research/reviewer/revision/ADP/protocol.md). See the [runner](../research/reviewer/revision/grid/run_finch.py) for FINCH usage.

## Withheld third-party method port

The comparison package's `hou/README.md` explicitly states that the upstream DBSCAN-DPC repository does not specify a redistribution license. That directory's Python port and associated runners were therefore withheld, and the original MATLAB code was neither downloaded nor bundled during import. Result tables, publication sources, the pinned commit, and verification records are retained to distinguish project measurements, parameter sensitivity, and externally reported values. Those records do not grant code redistribution rights.

## Measurement data

Original study sources include Sydney Urban Objects, processed HIPC/CytOpt cytometry acquisitions, public shape datasets, and Banknote data. Retained protocols identify original publishers, pinned commits, source hashes, and experimental units. Resampling or technical repeats are not counted as new independent donors.

Real per-point cytometry coordinates, original scans, bulk mixed-input archives, and bulk prediction archives are not uploaded. Public study donor IDs, scan IDs, and aggregate scores remain in provenance and result tables for paired tracing; these identifiers are not interpreted as real personal identities.

The reviewer package's synthetic rings, synthetic shells, synthetic examples, and score tables are retained. To refit external shape or measured datasets, obtain the original files from their publishers and follow the applicable terms. See [source-import.json](source-import.json) for file-level exclusions.

Per-point predictions/source indices and detailed JSON traces for real inputs were additionally excluded after automatic upload review. Renaming, compression, or encoding was not used to circumvent that decision. Aggregate and case-level scores are retained; excluded originals remain unchanged in the local source ZIPs.

## CTCEHC and DVIOC reconstruction increment

The CTCEHC adaptation imported on 2026-12-10 retains its [upstream BSD-3-Clause license](../research/extensions/2026-12-03/ctcehc/LICENSE.upstream), attribution, substituted-MST details and merge semantics. It has a documented redistribution basis; the previously withheld Hou method port remains excluded. The independent DVIOC reconstruction is project-side code, not author code.

Optional research dependencies also include NetworkX and Numba, installed separately rather than copied. External benchmark coordinates, associated point predictions and the script embedding compressed benchmark coordinates are withheld. Existing exclusions of measured point-level materials remain in effect. See [SOURCE_IMPORT.json](../research/extensions/2026-12-03/SOURCE_IMPORT.json) for file-level decisions.
