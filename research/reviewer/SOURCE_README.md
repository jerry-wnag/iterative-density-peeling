# Supplementary data and reproducible analysis for IDP 0.3.0

This supplement contains the frozen clustering implementation, the case-level records used in the manuscript, and programs for reproducing the numerical comparisons, the shell geometry diagnostics and all three manuscript figures.

## Results added during manuscript revision

The newer experiments reuse the frozen implementation and known benchmarks. Their parameter choices and analyses are retrospective with respect to the original historical and held-out scores.

| Article comparison | Stored evidence | Verification |
| --- | --- | --- |
| Single fixed EOM settings across single controls and measured subgroups | revision/grid/eom_joint_by_config.csv and eom_comparison.json | Recompute from the paired scores (command below and revision/grid/README.md). A total of 320 fits with min_samples above sample size remain explicitly inapplicable. |
| Prespecified versus historically selected transfer settings | revision/grid/frozen_transfer.csv | Rebuilt from the original 12-scan and 64-shell scores. |
| HDBSCAN leaf extraction and FINCH | revision/grid/extra_per_case.csv, finch_per_case.csv and modern_baselines.csv | Rebuild scores with the three full input archives and the cited upstream implementation or rebuild the summary directly from the supplied scores. |
| Residual refitting in frozen IDP 0.3.0 | revision/ablation/per_case.csv and transfer_per_case.csv with their two summaries | Reproduce all aggregate scores using only the Python standard library. The 15 synthetic six-layer fixtures are included for a coordinate-level replay of both policies. |
| Location of the first erroneous specialist refit and behavior on the six-layer rings | revision/mechanism/summary.json, case_diagnostics.csv and refit_events.csv | The 58 selected synthetic fixtures and executable trace are included. See revision/mechanism/README.md for an independent replay of the 73 policy–input comparisons. |
| DenMune feasibility | revision/denmune/protocol.md, STATUS.md and inventory.csv | Inventory only. The official implementation did not run with the available dependencies, and no DenMune score is reported. |

Run the following commands from the extracted supplement root. The full 48-configuration overview uses pandas and NumPy. Numerical tolerances, groups and source pins are documented in the experiment directories.

    G=revision/grid
    python "$G/summarize.py" --historical data/grid_per_case.csv --real data/real_97_per_case.csv --sydney data/sydney_heldout.csv --shell data/shell_heldout.csv --extra "$G/extra_per_case.csv" --finch "$G/finch_per_case.csv" --out recalculated_grid
    python revision/ablation/verify_scores.py
    python revision/ablation/run_ablation.py --source code --fixtures revision/ablation/six_regular_fixtures.zip --output replay-six --workers 2

The final command needs NumPy and SciPy. It fits both 0.3.0 policies in both arms on each of the 15 inputs and compares each unablated prediction with the stored point labels. Whole-archive coordinate reruns for 1,614 release inputs and 76 transfer inputs require the larger release and study archives specified in revision/ablation/README.md. The earlier SPR ablation in data/refit_ablation.csv is retained for historical provenance. Frozen version 0.3.0 ablation results reported in this revision are in revision/ablation/.

## Reproduce the original tables

Extract the ZIP. From the directory containing this file, run

    python reproduce.py --output results.json

Python 3.10 or later with its standard library is sufficient. The program checks SHA-256 fingerprints, checks case-by-configuration completeness for each benchmark panel, validates historical aggregates against the archived 74-row table, and writes unrounded results as JSON. Without an output argument it prints the JSON. Repeated runs with the same inputs produce the same summary.

| JSON section | Manuscript result |
| --- | --- |
| historical.grid | All 74 operating points, including strict and 95% single-cluster preservation, rare IoU on rings and CD4/CD8 ARI |
| historical.pareto | Empirical nondominated configurations and the number of competitor configurations dominated by each IDP policy |
| heldout | The eight frozen configurations on the 12 Sydney scans and the 64 synthetic shells, plus shell connectivity diagnostics |
| real | The fixed IDP and HDBSCAN results on the 97-input follow-up, source-specific comparisons, paired differences, empirical HDBSCAN grid maxima and timings |
| supporting | Earlier paired removal/refitting ablation, 785 historical targets, and seed/order sensitivity on 90 rings |

To rerun the shell connectivity test directly on regenerated coordinates, install NumPy and SciPy and run

    python check_shell_geometry.py

The shell generator in code/shell_generator.py is copied from the held-out experiment. For each reference layer, the checker compares its longest within-layer MST edge with its nearest distance to a different layer. It verifies all 64 rare-layer ratios, all 64 full-partition ratios and both threshold indicators. Ground-truth layer identities enter only this post-fit diagnostic. The generator and the IDP implementation are supplied separately so that a reviewer can also fit IDP on new or regenerated coordinates. For example, from the extracted directory, with NumPy and SciPy installed

    PYTHONPATH=code python -c "from idp import fit_predict; print(fit_predict([[0.,0.],[1.,0.],[0.,1.],[1.,1.]]))"

## Reproduce Figures 1 and 3

From the extracted package, run

    python figures/plot_manuscript.py --output-dir plots

The script writes figure1 and figure3 in three formats to plots/. PDF contains vector objects and embedded fonts. SVG uses paths for its shapes and glyphs. PNG provides a 360 dpi preview. The supplied PDF/SVG artwork in figures/vector/ reproduces the manuscript figures. This rendering used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and the bundled DejaVu Sans font. Rendering details can vary across versions.

Figure 1 includes all 74 historical configurations. The x coordinate is strict single-cluster fidelity on 375 controls. The y coordinate is the mean rare-cluster IoU on 90 multilayer rings. The comparator-only frontier has six distinct coordinate pairs. The pooled frontier of the 74 settings consists of the two IDP policies. For a fidelity threshold x between two adjacent frontier settings, the dashed step gives the highest observed IoU among settings with fidelity at least x. Steps connect the extreme observed frontier configurations within each family of settings. Every marker denotes an observed setting and configurations at identical scores overlap. The magnified window contains 64 of the 72 comparator configurations. The supplementary retrospective leaf and FINCH settings are tabulated separately in revision/grid/.

Figure 3 uses two archived two-dimensional examples in figures/examples/. Each compressed NumPy file contains X (unaltered row order), truth (reference layer), archive and specialist (predicted labels). All four arrays use the same point order. The historical release stored the specialist workpoint under the key hold. The standalone examples rename that key to specialist. Black outlines identify all 12 members of the sparsest reference layer. For visual comparison, predicted labels are aligned to reference layers by a one-to-one assignment that maximizes total IoU. Additional predicted clusters receive distinct colors. Original assignments are preserved in the files.

| Example file | Layer sizes | Archive clusters / rare IoU | Specialist clusters / rare IoU |
| --- | --- | --- | --- |
| historical_fresh__quad_iid_01.npz | 500, 120, 32, 12 | 1 / 0 | 6 / 2⁄3 |
| sheared_curve_2d_g0_c0_r0.npz | 192, 80, 32, 12 | 1 / 0 | 2 / 0 |

## Reproduce Figure 2 from the measured LiDAR data

Two inputs can provide the measured coordinates. Supply either the complete data file from the [original Sydney Urban Objects dataset](https://www.acfr.usyd.edu.au/papers/SydneyUrbanObjectsDataset.shtml), or the exact sydney_ext_02738.npz fixture from external/inputs.zip of the frozen study package. Only one source is needed.

    python figures/lidar/make_figure2.py --raw-archive /path/to/sydney-urban-objects-dataset.tar.gz --output-dir plots

or

    python figures/lidar/make_figure2.py --scan-fixture /path/to/sydney_ext_02738.npz --output-dir plots

The output is figure2.pdf, figure2.svg and figure2.png in plots/. The fixture option verifies the file hash, all stored reference labels, the instance list and the acquisition row identifiers of the 26 displayed returns. The traffic-sign example is scored using the full 2,048 retained points in three dimensions.

The ZIP includes frozen labels and identifiers for Sydney scan 2738. The script reads measured coordinates from the original archive, which had SHA-256 `8b6adb81d4ca18bb4d03cf78aca7b840e5b0769e4df0187e14b98fff41e3cbf3` in our run. The plot shows the X–Z projection of the reference traffic sign and the adjacent object. Each method clustered the complete retained foreground scan in three dimensions. The source collection is credited to Alastair Quadros, James Underwood and Bertrand Douillard (2013). Data attribution and original object identities are also available in data/sydney_manifest.csv.

## Cohorts, scores and data sources

* **Historical grid.** data/grid_per_case.csv has 36,630 rows (495 inputs × 74 configurations). The 495 inputs comprise 45 regular rings, 45 randomly sampled rings, 375 single-cluster controls and 30 cytometry subsamples from two donors. The historical development archive data/history_1614.csv contains overlapping cases and includes a previous 0.2.0 policy for release comparison. The 785-target results use group=historical and role=target with policy=archive or specialist. Multiple policy rows for the same case are paired observations. Table data/grid_74_configs.csv retains every evaluated configuration, including dominance flags. Competitors are scikit-learn HDBSCAN (EOM), OPTICS (Xi extraction) and SCAN on the union-symmetrized Euclidean nearest-neighbor graph. For HDBSCAN, the configuration H_m4_s4_a0 means minimum cluster size 4, minimum samples 4 and allow_single_cluster disabled. For example, O_m4_s4_x05 means minimum cluster size 4, minimum samples 4, Xi 0.05. For SCAN, S_k10_e70_u4 means graph degree parameter 10, structural similarity cutoff 0.70 and minimum neighborhood size 4. Each method had 24 historical configurations. Each IDP policy had one.
* **Held-out scans.** data/sydney_heldout.csv has 12 foreground-only Sydney Urban Objects scans × 8 configurations. data/sydney_manifest.csv records scan identities, retained-point counts and the official foreground instance names. Original coordinates are from a single collection and instrument. The 12 scans excluded previously used scans and their named instances. See the [Sydney Urban Objects dataset](https://www.acfr.usyd.edu.au/papers/SydneyUrbanObjectsDataset.shtml).
* **Held-out synthetic data.** data/shell_heldout.csv contains 64 inputs × 8 configurations. Families are two-dimensional sheared curves and three-dimensional sheared surfaces. data/shell_manifest.csv contains the generator and fitting seeds. The two IDP policies, three prespecified competitor configurations and three historically selected configurations were held fixed on each held-out set. Selection minimized squared distance to the ideal historical Pareto coordinates.
* **Real-data follow-up.** data/real_97_per_case.csv contains 4,850 fits, 97 inputs × 50 configurations (two IDP, 48 HDBSCAN). Its nine named groups are retained. Original measurements comprise 15 Sydney scans (3 development and the same 12 retained scans), 35 binary CD4/CD8 inputs (30 historical + 5 further subsamples) and 17 CD4-subtype inputs (10 historical + 7 further subsamples). The cytometry data come from the same two HIPC Stanford donors, 1228 and 1369. Neither resampling a donor nor allowing repeated source cells creates a new biological replicate. A further 30 inputs are controlled thinning variants from ten original Sydney scans. Each source contributes three reduced target sizes (4, 8 and 16 points). The script reports both case-level and source-scan paired differences. Comparing this file with the grid or the held-out Sydney study therefore requires matching input identifiers. The two studies' counts cannot be added to obtain a total number of independent cases. The same official gate and instance labels can occur in multiple analyses. The original cytometry source and gating workflow are described in the [CytOpT HIPC tutorial](https://sistm.r-universe.dev/CytOpT/doc/CytOpt_HIPC.html).
* **Time.** data/real_timing.csv contains two recorded runs of each of four policies/configurations for 19 cases (152 timings). The reported per-configuration median pools individual timings. For a paired runtime ratio, first average the two times within each case and configuration, form the ratios, and then take the median over the 19 cases. Wall times describe this run and its software/hardware environment.
* **Earlier refitting ablation.** data/refit_ablation.csv is the original archive_runs.csv from the earlier SPR experiment. The comparison pairs spr with no_refit by (phase, case). It includes cases with a known exact-partition flag in phases history, fresh and holdout, giving 970 pairs. The separate diagnostic phase contains five examples. Six-layer regular rings (15 pairs) are a subset of the 970. Both arms remove the selected core. Only spr also re-runs the base partition on the residual.
* **Seed and order.** data/ring_stability.csv contains one alternate seed and one alternate input order per case for 90 historical rings in specialist mode. A matching partition allows relabeling.
* **Algorithm.** The six files under code/idp are the unchanged runtime modules of release 0.3.0. The public calls are fit and fit_predict. All IDP fits cover every input point. The original grid recorded Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and scikit-learn 1.8.0.

Rare IoU uses a one-to-one assignment between reference groups and nonnegative predicted clusters that maximizes total IoU. Each unmatched true group has zero IoU. Tied smallest reference groups share equal weight. Each input receives equal weight within a reported subgroup. Coverage is the proportion of points assigned a nonnegative label. Adjusted Rand index (ARI) includes all rows with negative labels pooled together. Exact recovery requires full coverage and identical partitions up to label permutation. Rare_full counts inputs with rare IoU exactly one. The secondary target_iou column is retained from the follow-up archive. The primary rare IoU tables use rare_iou throughout.

The two parameter grids have different purposes and configuration budgets. The follow-up HDBSCAN grid uses minimum cluster size in {4, 8, 16, 32}, minimum samples in {3, 4, 5, 8, 16, 32} and both values of allow_single_cluster. Its rowwise and group maxima describe attainable values within that grid. Fixed settings provide paired comparisons without selecting a new configuration per test case. A pair of configurations with the same coordinates is preserved on the empirical front if neither is dominated.

## Provenance and scope of the archive

The analysis records are release 0.3.0 outputs and historical archives identified in the manuscript. This compact package supports a score-level reproduction and a coordinate-level synthetic geometry check. Raw scans, point-level cytometry measurements and the larger historical fixtures and prediction archives are available through the upstream data sources and the authors' full reproduction packages. Exact replay of all original fits uses those matching full fixtures, input orders, seeds and source versions. The supplementary scores retain failing outcomes and rejected points. No redistribution license is added here.

## Additional density-peaks comparisons

Section 5.2 and Table 6 add the DADApy advanced density peaks comparator. The original 74-configuration grid, Figure 1 and the released IDP implementation are the historical versions. Section 5.7 and Table 8 add separate external comparisons with the sequential method of Hou et al. The reader can distinguish measured results from externally reported scores using the following files.

| Comparison | Evidence | Files |
|---|---|---|
| DADApy ADP | New fits at a fixed setting on 495 historical and 76 transfer inputs, all successful labels rescored. A second run handles duplicate coordinates explicitly. | revision/ADP/README.md, summary.csv, raw/ and dedup/ |
| DBSCAN-DPC on planar shapes | IDP reruns on twelve named benchmarks. Comparator ARIs are transcribed from Chen and Zhao, not locally fitted. All 16 names and inclusion decisions are listed. | revision/hou_shapes/README.md, sources.csv, table.csv |
| DBSCAN-DPC on Banknote | Scoring of a third-party prediction and new IDP partitions on 1,372 aligned observations, including a standardized-coordinate sensitivity analysis. | revision/hou_external/README.md, scores.csv, audit.json |
| DVIOC | Published methodological comparison and sources checked for reproducible numerical evidence. | revision/availability/DVIOC_availability.md |

The additional density-peaks studies reuse an existing benchmark and already published datasets. The evidence types, settings, denominators and ground-truth conventions above apply to the new comparisons only.
