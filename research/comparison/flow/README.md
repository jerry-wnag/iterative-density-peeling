# HIPC paired flow comparisons, 2026-12-02

## Newly evaluated acquisitions

The 18 paired measurement and annotation files cover three donors with three technical replicates each at Stanford and at Yale. Two complete Stanford acquisitions are the historical ones. The other 16 files comprise seven Stanford and nine Yale acquisitions. Six of these come from the previously untested donor, repeated across the two centers. Each acquisition contributes one 2,048-event binary CD4/CD8 task and one 2,048-event four-subtype task. Sampling uses fixed draws in random order. Subtype tasks start within the four published CD4 gates and test CCR7/CD45RA coordinates. Binary tasks use CD4/CD8 coordinates. This collection provides technical replicates, not 16 new independent donors. Matched rare IoU averages equally across files. Full-partition ARI includes all points and keeps the rejected points as one label.

| 16 previously unevaluated acquisitions, per task | Binary rare IoU | Binary ARI | Four-subtype rare IoU | Four-subtype ARI |
|---|---:|---:|---:|---:|
| IDP 0.3.0 archive | 0.93667 | 0.93649 | 0 | 0 |
| IDP 0.3.0 specialist | 0.98700 | 0.97935 | 0.19524 | 0.00617 |
| HDBSCAN A | 0.88680 | 0.74139 | 0.20709 | 0.01682 |
| HDBSCAN B | 0.99960 | 0.99091 | 0.01786 | 0.01625 |
| ADP | 0.99490 | 0.99610 | 0.17690 | 0.80621 |

A and B are the manuscript's fixed sklearn EOM settings. A uses min_cluster_size=4, min_samples=4, allow_single_cluster=False. B uses 4, 5 and True. The ADP row uses the previously specified exact-duplicate mapping for binary inputs. All 18 raw binary ADP fits returned a nonfinite density error. The four-subtype inputs had no duplicate coordinates and the ADP results agree between treatments. The ADP replication branch provides the fitting program and its environment.

Specialist vs B on 16 new binary acquisitions gave 0 wins, 5 ties and 11 losses on smaller-class IoU. Specialist recovered the two-class partition exactly on 3/16 cases and B on 10/16. On four-subtype inputs, specialist produced one cluster on 10/16, two on 5/16 and three on 1/16. It recovered one smallest class exactly, without an exact four-cluster partition. The smallest subtype had 4–102 cells in each 2,048-cell draw. The smaller binary class had 528–1,000. For the six acquisitions from the new donor, IDP specialist binary rare IoU and ARI were .98944 and .98221. The corresponding HDBSCAN B scores were .99982 and .97921; ADP reached .98757 and .99095. Use both metrics and report the chosen version.

## Files and reproduction

The code used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 and scikit-learn 1.8.0. Starting with this directory:

```bash
python external/fit_transfer.py --core core --metrics-dir real_idp
python paired_flow.py --core core --real real_idp --output paired_reproduced
OPENBLAS_NUM_THREADS=1 python audit_cd4.py
python verify_external.py
```

The first command uses the 36 sampled input arrays already in external/cases. Fitting only receives features and the IDP seed. To recreate those arrays from the upstream files, use `python external/fetch.py` with internet access and then `python external/prepare.py`. The optional --historical-reference-dir accepts the original archive's real_idp/data/cytometry folder. Both old Stanford acquisitions matched the reference seven-marker arrays to a maximum absolute coordinate difference of 4.5e−16 and the complete labels agreed. The identity of donor 2 as 1349 follows by elimination from the published three IDs and the verified matches for donations 1 and 3. The authors' patient/replicate assignments are read from CytOpt_More_Results.ipynb. The original coordinates are already processed and gated measurements rather than unprocessed FCS files.

The paired_flow command replays the original 20 case files using the archived seeds. All 20 old SPR-Major outputs and all 40 v0.3.0 outputs agree point-for-point with their stored reference vectors. The legacy author-package HDBSCAN column is rescored from saved predictions. The A and B columns are fresh sklearn fits. In the earliest ten binary inputs, SPR-Major's mean ARI was .30000, archive .89918, specialist .99001 and B .99586. Seven old single-cluster failures were all split by specialist and gave ARI .9733–1.0000, although across all ten specialist produced 3–4 groups in nine cases. The ten early four-subtype cases have specialist rare IoU .06580 and ARI .00079.

`external/protocol.md` retains the original plan and its pre-fit amendment. `external/manifest.csv` lists the sample-level identity, sizes, drawn label counts and preprocessing scales. `external/scored/cases.csv` contains all 144 fixed fits. In `external/adp/per_case.csv` the failed raw ADP rows are retained. `external/scored/summaries.csv` gives the mutually overlapping subgroups, including the six acquisitions on the new donor. `audit_results/case_summary.csv` and `audit_results/details.json` describe the KDE/MST/Gap stages for the original ten binary inputs. `paired/cases.csv` records the original twenty input comparisons. The bundled validation/fixtures.zip contains only the required 20 original entries. The repository's raw bulk CSVs can be downloaded using the pinned fetcher.

Sources: [authors' CytOpT data and scripts, pinned release](https://github.com/Paul-Freulon/CytOpt/tree/805a27098c85219fc7a578cb5a004b274b6f14db), [CytOpT author paper](https://doi.org/10.1214/22-AOAS1660), [original HIPC study](https://doi.org/10.1038/srep20686), [CytOpT-R data and donor description](https://cran.r-project.org/web/packages/CytOpT/refman/CytOpT.html). Legacy comparisons use the user's IDP_real_geometry_reproduction_20261130.zip, the IDP 0.3.0 release fixtures, and the CD4/CD8 diagnosis. No changes were made to either generation of the IDP algorithm.
