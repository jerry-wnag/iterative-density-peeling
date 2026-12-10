# Latest comparison and verification materials

[简体中文](README.md) | **English**

This directory retains result tables, protocols, analysis records, and project-side runners from the comparison package dated 2026-12-02. Its original description is in [README_zh.md](README_zh.md) (Chinese), and the full source archive's checksum manifest is in [SOURCE_SHA256SUMS.txt](SOURCE_SHA256SUMS.txt).

This is a curated selection, not a complete extraction of the original ZIP. ZIP inputs, measured coordinates, prediction NPZ files, and third-party method ports mentioned in the source instructions are not all included, so not every original command can run directly. Real-data refitting requires the original package or upstream data obtained under the study protocols.

Read `lidar/fresh/summary.csv`, `flow/external/scored/summaries.csv`, and the scores and source records under `adp/` and `hou/` directly. Hou tables distinguish local-port results, additional parameter sensitivity, and externally published tables; interpret them according to the original README and protocols.

Seven files byte-identical to reviewer materials are not stored twice. The current production core is consolidated in the repository-root `idp/`. See [source-import.json](../../docs/source-import.json) for original-to-retained paths, every omitted member, and its exclusion reason.

The [repository reproduction guide](../../docs/reproducing.en.md) describes workflows fully executable using the included synthetic materials.

Comparison JSON audit records, real-cytometry per-point diagnostic tables, and natural-target stage details are also excluded to avoid uploading fine-grained indices for measured inputs. Retained case-level scores support descriptive paired comparisons. Verification procedures in the source README that need those detailed records still require the local original package; those records are not fully supplied here.

A full English translation of the original Chinese package description is available in [Original package overview](README_source.en.md). It describes the source ZIP, with its original scope and prerequisites.

## Experiment increments dated 2026-12-03

The [CTCEHC and independent DVIOC reconstruction comparisons](../extensions/2026-12-03/README.en.md) are stored separately, with canonical scores, distributable implementations, generated-data reproduction assets and Figure 1 coordinates. The existing directory and its earlier-stage source records remain intact. Reconstruction results are distinguished from the authors' implementation.
