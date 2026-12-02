# IDP 0.3.0 curated reviewer materials

[简体中文](README.md) | **English**

This directory retains the frozen implementation, score tables, geometry generator, project-side verification scripts, and synthetic replay data. The original supplement's instructions and complete manifest are preserved byte for byte as [SOURCE_README.md](SOURCE_README.md) and [SOURCE_SHA256SUMS.txt](SOURCE_SHA256SUMS.txt).

Four non-synthetic per-point prediction/source-index NPZ files are excluded: ADP raw/deduplicated labels, Hou shapes labels, and the Sydney 2738 index. Automatic upload review classified the broad real-study prediction archive as potentially outside the curated scope, so these files were not included in the repository commit. Their omission does not affect core installation, score reaggregation, synthetic geometry checks, or either synthetic replay suite.

`SHA256SUMS.txt` is a newly generated manifest for the current curated directory. The complete original manifest still applies to the original local ZIP. `reproduce.py` checks the current manifest and reaggregates the same CSV tables; the algorithm source and scoring logic are unchanged. Workflows in the original instructions that need excluded NPZ files, measured coordinates, or external implementations still require those inputs from the original package or upstream publishers.

See the [reproduction guide](../../docs/reproducing.en.md) for verified repository commands and the [source map](../../docs/source-import.json) for member-level selection decisions. Both synthetic examples and both synthetic fixture ZIPs are retained; real per-point data are excluded.
