# Original comparison package overview

[Curated repository materials](README.en.md) · [Original Chinese text](README_zh.md)

This is an English translation of the original `README_zh.md`. It describes the complete source ZIP dated 2026-12-02. Some data, diagnostic records, and third-party runners described below are excluded from this curated repository; use the [curated overview](README.en.md) and [repository reproduction guide](../../docs/reproducing.en.md) for its actual contents and executable workflows.

## IDP 0.3.0 comparisons on identical inputs and real-data transfer checks

The study concerns the released, fixed `archive` and `specialist` policies. A four-page Chinese report presents the main numbers, specific errors, and suggestions for manuscript wording. These outputs are research checks and do not overwrite the original submission files. The source ZIP contains paired case-level results and code.

## Results navigation

- **Natural scans.** `lidar/fresh/summary.csv` and `per_scan.csv` describe 8 additional Sydney foreground scenes that had not previously been used and whose named instances do not repeat. `manifest.csv`, `audit.csv`, and `protocol.md` record inclusion rules and all exclusion reasons. `natural_target_stages.csv` and `region_trace.json` diagnose the smallest object after scoring. Only foreground XYZ coordinates were used, from the same acquisition project.
- **Controlled thinning and over-splitting.** `lidar/results/summary.csv` covers the original 12 scenes and 7 of those scenes × 5 resamples × 3 retained-point counts. Denominators share source scenes. `paired_scores.csv` also contains small-neighborhood HDBSCAN comparisons on binary cytometry populations and single-cluster controls. The earlier 10/10 on ten scenes and the present 33/35 after resampling seven scenes use different experimental units. In scikit-learn, `min_samples` includes the point itself.
- **Cytometry.** In `flow/external/scored/summaries.csv`, `novel_acquisitions` denotes 16 previously unused acquisitions; `new_donor` denotes donor 1349 with 3 technical repeats at each of two centers. `old_acquisitions` explicitly marks two earlier acquisitions retained for checking. `flow/paired` and `flow/audit_results` provide case-level cross-version comparisons and failed decision thresholds on the same older cells. See `flow/README.md`.
- **ADP and Hou.** `adp/` records three or five global DADApy parameter settings, exact deduplication and label backfilling, and all failures. `hou/` distinguishes author-example settings, additional small-neighborhood sensitivity, and externally published tables; the full package includes a Python port, Octave checks, and input/label fingerprints. `hou/DVIOC.md` records sources for a DVIOC comparison whose same-input numerical results have not been established.
- **Metrics.** ARI includes all points, with noise treated as one label. Smallest-class IoU uses a one-to-one assignment between non-noise predictions and reference classes that maximizes total IoU. Rejected points remain in the reference denominator; equally small classes are averaged. “Smallest class completely recovered” requires IoU=1. “Entire partition completely recovered” requires a one-to-one correspondence between predictions and reference classes over all points. These criteria are particularly easy to confuse in cytometry and nested rings.
- **Sources.** Sydney Urban Objects from the University of Sydney; HIPC acquisitions released by the CytOpt authors; DADApy commit `947c05da90dfcffa8e642bf9ce4a238286ef2edc`; Hou example commit `2ccbb144988cd2f10b8a2574576e0e5a2cdaf35c`. Subdirectories contain DOIs, provenance, selection scripts, and hashes.

## Verification in the original full package

The original run used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, pandas, and scikit-learn 1.8.0. ADP fitting commands additionally require the pinned authors' DADApy implementation and dependencies described in `support/reference_ADP.md`. Checking existing scores alone does not require DADApy.

The following are the original full-package commands, with its top-level directory as the working directory. They are retained as source instructions; several require files or runners excluded from the curated repository.

```bash
python lidar/verify.py
python lidar/run.py
python lidar/stress_shape.py
python lidar/audit_targets.py --fresh
python lidar/fresh/diagnose_regions.py
python lidar/fresh/score.py
python flow/verify_external.py --help
python hou/run_direct.py --inputs lidar/fresh/inputs.zip --out rerun_hou_8
python adp/extend_adp.py --fixtures support/fixtures.zip --external lidar/inputs/scans.zip --score-dir support --out rerun_adp_55
python adp/extend_synthetic.py --fixtures support/fixtures.zip --shell lidar/inputs/deformed_shells.zip --grid support/grid_per_case.csv --score-dir support --out rerun_adp_synthetic
```

The official LiDAR archive can be checked by running `python lidar/fresh/get_source.py` followed by `python lidar/fresh/prepare_remaining.py`. The latter reuses the earlier study's row-matching function and verifies the downloaded archive's SHA-256. Actual fitting inputs for the added scans were included in the original full ZIP. Additional cytometry, ADP, and Hou commands are described in the respective source READMEs. The original `SHA256SUMS.txt` verifies extracted full-package contents. Reports involving measured objects are descriptive paired results.
