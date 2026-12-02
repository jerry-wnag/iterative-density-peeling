# Revision-stage comparator experiment

## Scope

This directory extends the original 495-input, 74-setting historical benchmark. The published IDP working points, original predictions and EOM/OPTICS/graph SCAN transfer choices are unchanged. All new comparisons are revision-stage, post-hoc analyses.

1. The real study already contained 48 EOM settings and two IDP working points on 97 inputs. The present calculation evaluated those 48 EOM settings on all 375 original single-cluster controls, including the 24 settings absent from the original grid. Of 18,000 required setting/input pairs, 17,680 yielded predictions. Eight settings have min_samples=32, exceeding the available observations in 40 inputs each. The 320 inapplicable pairs carry an explicit status and blank predictions. No parameter was clipped. On the 9,000 pairs also in the original 24-point EOM grid, the cluster counts, coverage, rejection counts, rare IoU, exact indicator and ARI match the archived values within 1e-12.
2. The post-hoc HDBSCAN leaf extraction experiment used all 24 original HDBSCAN parameter combinations on 495 historical, 12 previously held-out LiDAR and 64 new-generator shell inputs (13,704 direct fits). For each min_cluster_size/min_samples combination both choices of allow_single_cluster returned identical per-row labels on all 571 inputs. This is an observed result of 6,852 paired runs in scikit-learn 1.8.0. Unlike the historical transfer choices, the leaf transfer row was chosen during the manuscript revision, using only the historical two axes.
3. FINCH (S. Sarfraz, V. Sharma, R. Stiefelhagen, CVPR 2019, pp. 8934–8943; doi:10.1109/CVPR.2019.00914) was run once per input, on the same 571 inputs. The public authors' implementation was used, with Euclidean distance, automatic early stopping, exact distances (all inputs below the default 20,000-point ANN threshold), random_state=0 and no requested cluster count. Two fixed readouts are scored: first and last returned partitions, giving 1,142 score rows. The implementation discards a final trivial one-cluster level, so neither endpoint should be expected to return one intact group for a single-object dataset. This is an evaluation of the two named policies, not an oracle choice of hierarchy level for each input. The earliest 74-setting benchmark and the post-hoc 26-setting extension are distinct. The measured-subgroup comparison on 97 inputs uses EOM; FINCH and leaf were not run across those 97 derivatives.
4. Each fixed EOM setting is characterized by the nine original measured-data subgroup means. The 35 binary subsamples share two donors. Ten source scans contribute all 30 thinned inputs. Strict one-group preservation counts exactly one nonnoise cluster containing every point. Optimistic upper bounds count every inapplicable run as a success. The comparison does not equate a rejected point with a new cluster. Margin and membership conditions in eom_comparison.json are descriptive, with numerical comparison tolerance 1e-12.

## Recalculate from the supplied scores

From the root of the reviewer supplement, with Python 3.12 and pandas 2.2 or later:

    G=revision/grid
    python "$G/summarize.py" --historical data/grid_per_case.csv --real data/real_97_per_case.csv --sydney data/sydney_heldout.csv --shell data/shell_heldout.csv --extra "$G/extra_per_case.csv" --finch "$G/finch_per_case.csv" --out recalculated_grid

This step uses no external data or FINCH installation. It produces eom_joint_by_config.csv (all 48 EOM settings with the two IDP policies), eom_comparison.json (simultaneous comparisons and maxima), modern_baselines.csv, modern_meta.json, and frozen_transfer.csv. It checks the overlapping original results as above before summarizing.

## Rerun the fits

The larger 0.3.0 grid and independent-test archive provides the original input coordinates. In its extracted idp030-study/ directory the three files are core030/validation/fixtures.zip, external/inputs.zip and shell/inputs.zip. benchmark_metadata.json lists their SHA-256 fingerprints. There is no requirement to refit if using the supplied score tables to reconstruct the article results.

Let STUDY point to that extracted idp030-study directory. From the reviewer supplement root:

    G=revision/grid
    python "$G/run_baselines.py" --fixtures "$STUDY/core030/validation/fixtures.zip" --sydney "$STUDY/external/inputs.zip" --shell "$STUDY/shell/inputs.zip" --grid data/grid_per_case.csv --workers 4 --out baseline_replay

FINCH public implementation (package metadata version 0.2.3), pinned upstream commit:
https://github.com/ssarfraz/FINCH-Clustering/tree/3a69169586f23bcec4f420df167549567c07bf07

Install its code with its original dependencies, e.g.:

    python -m pip install "git+https://github.com/ssarfraz/FINCH-Clustering.git@3a69169586f23bcec4f420df167549567c07bf07"
    python "$G/run_finch.py" --fixtures "$STUDY/core030/validation/fixtures.zip" --sydney "$STUDY/external/inputs.zip" --shell "$STUDY/shell/inputs.zip" --grid data/grid_per_case.csv --workers 3 --out baseline_replay/finch_per_case.csv

The exact-distance path used here does not require FAISS or pynndescent. The upstream code is not redistributed in this supplement. Original upstream Git blob hashes were verified: finch/finch.py 9312a074fb660a3a707a3aaf7016e89fc5c2820b, finch/finch_utils.py 6c4f72952df7837e990491f6122dd6e514f2b385, finch/__init__.py baffdaf0f9c9a2cdd1f1a5a5f570f76a3d9f1caf. The empirical environment was Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and scikit-learn 1.8.0.

Published paper: https://openaccess.thecvf.com/content_CVPR_2019/html/Sarfraz_Efficient_Parameter-Free_Clustering_Using_First_Neighbor_Relations_CVPR_2019_paper.html
