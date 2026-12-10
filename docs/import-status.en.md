# Provenance and verification record

[简体中文](import-status.md) | **English**

Verification date: 2026-12-02. The frozen IDP 0.3.0 core and reproduction workflows executable on the included synthetic data have been imported. Repository visibility was read back as private before uploading. TCCT and other repositories were not modified.

## Source and version checks

| Original archive | Size | SHA-256 |
| :--- | ---: | :--- |
| IDP_0.3.0_Reviewer_Supplement.zip | 3,415,064 bytes | `a05f6f0e6d88319db8c3ecf26ebb38fecb96907a3e265a22aaa06b01353b1b60` |
| IDP_0.3.0_对照数据与复核代码.zip | 40,744,738 bytes | `124ba7bddf7a6e7346ca156e395f95d826eb1a183cf84cc213f60d9519963933` |

Both archives passed ZIP CRC checks, and all 93 + 265 members listed in their original manifests matched their SHA-256 digests. The six modules in the reviewer's `code/idp/`, the comparison package's `lidar/code/idp/`, and its `flow/core/idp/` are byte-identical. The production core and original 0.3.0 installation configuration were taken from the last location.

The root `idp/` contains only the six production modules, with both operating points retained separately. Core formulas and logic were preserved. Curated compact reviewer materials are in `research/reviewer/`; the duplicate core there is an intentionally retained reference snapshot associated with the source package's checksums. The latest comparison materials were curated and deduplicated.

## Duplicate-content checks

All 173 imported source files retain their original bytes. Seven comparison files identical to reviewer materials were omitted, saving 4,926,240 bytes; duplicate production-core copies were also removed. Three identical earlier technical-review documents were not uploaded again. The archived expanded technical review remains unchanged.

See [source-import.json](source-import.json) for file-level provenance, hashes, and all 194 excluded source members with reasons. This counts archive members, including duplicate core copies; it does not mean 194 independent research subjects were removed.

## Dependencies and installation checks

The original `pyproject.toml` is retained. Core dependencies are NumPy and SciPy, with Python ≥ 3.10. The project was built using existing dependencies without network access and installed into an isolated target directory. The actual loaded source location was checked, and all six installed modules matched the source bytes. Both operating points returned two clusters on the minimal two-island example.

The verification environment was Windows, Python 3.13.5, NumPy 2.1.3, and SciPy 1.15.3. This does not claim acceptance on an independently isolated host.

## Execution and reproduction checks

| Check | Executed result | Evidence scope |
| :--- | :--- | :--- |
| Manuscript-score reaggregation | Original-manifest, 495×74 configuration-panel, and aggregate checks passed | Recomputed stored scores; no refitting |
| Two 0.3.0 ablation tables | Verified 3,228 historical policy pairs and 152 transfer policy pairs | Not full coordinate-level replay |
| Shell geometry | Regenerated all 64 inputs; both distance/MST diagnostics matched | Independent geometry, not IDP performance |
| Six-layer rings | 15 inputs, 60 fits in paired arms; 30 normal predictions and 42,780 label IDs matched | Known failures retained: each normal-arm policy achieves exact recovery on 14/15 inputs |
| Residual mechanism | 58 inputs, 73 pairs, 146 fits; 73 diagnostic rows and 114 event rows matched | Selected post-hoc synthetic subset; floating-point tolerance 1e-12 |
| Archived-example regression | 2 inputs × 2 operating points; original fitting seeds and per-point label IDs matched | Imperfect archived predictions retained |

These input sets overlap and cannot be added into an independent sample count. Run outputs and environment records are in [validation/2026-12-02](../validation/2026-12-02/verification.json). The full 1,614-input release cohort, complete real-data studies, and third-party methods were not rerun.

## Third-party license checks

The MIT License originally added by the user is retained. Runtime dependencies and third-party algorithm libraries are installed separately; their source and environment directories are not bundled. The comparison package states that the Hou upstream project does not specify a redistribution license, so its Python port and related runners are withheld. Scores and source records remain, with evidence types distinguished. See [third-party dependencies and data](third-party.en.md).

## Sensitive-data and large-file checks

Real cytometry coordinates, original scans, bulk mixed-measurement archives, bulk prediction NPZ files, caches, environments, and auxiliary logs are excluded. Two synthetic examples and two synthetic replay ZIPs from the reviewer package are retained. Public donor/acquisition identifiers in result tables support provenance matching; they are not interpreted as real personal identities.

The archived DOCX's XML, properties, and relationships showed no email addresses, common private-key or token patterns, macros, ActiveX, embedded objects, or external document relationships. Checks of newly imported text and archives are recorded in machine-readable verification outputs. Pattern scanning does not establish a safety conclusion for materials that were not imported.

## Excluded materials

Both original ZIP files remain unchanged locally and were not uploaded wholesale. The comparison package's 7 ZIPs, 98 NPZ files, Hou code with unresolved redistribution terms, older SPR source, and auxiliary logs are omitted. Real-data runners that depend on those paths need the original package or upstream materials; the curated directory is not the complete source ZIP.

See the [reproduction guide](reproducing.en.md) for installation, score reaggregation, geometry checks, and synthetic replays that can run from this repository.

## Additional exclusions after automatic upload review

Automatic review rejected the ADP per-point prediction archive covering real HIPC/Sydney research inputs as potentially outside the curated upload scope. Inspection established that both ADP files contain only one-dimensional integer prediction labels, without coordinates. To narrow the upload scope, both ADP label files, the Hou shapes labels, and the Sydney source index—four NPZ files in total—were nevertheless excluded; the rejection was not bypassed. Original ZIPs and complete manifests remain locally. The repository retains the original manifest separately and uses a generated active manifest for the curated reviewer directory. Score CSV files, the core, scoring logic, and synthetic reproduction materials remain unchanged.

Automatic review subsequently rejected detailed audit text containing per-point indices from real cytometry inputs. All comparison-package JSON audit records, `flow/audit_results` tables, and `natural_target_stages` tables were also excluded. They were not uploaded through a different encoding or indirect route. Case-level score CSV files, original protocols, project-side scripts, and synthetic reproduction materials are retained.

## Subsequent experiment import on 2026-12-10

The preceding counts describe the 2026-12-02 checkpoint. See the [2026-12-03 experiment increment](../research/extensions/2026-12-03/README.en.md) for new archives, file-level decisions, the complete local audit and the generated-data scope available in this repository. Frozen core modules and earlier imported source files remain unchanged.
