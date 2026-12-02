# Density Peaks Advanced (DPA) comparator

The paper calls the method **Density Peaks Advanced (DPA)**. Its authors' DADApy library names the implementation `compute_clustering_ADP`. It is distinct from both DVIOC and Hou et al.'s DBSCAN-DPC.

- Method: M. d’Errico, E. Facco, A. Laio, A. Rodriguez, *Automatic topography of high-dimensional data sets by non-parametric Density Peak clustering*, Information Sciences 560 (2021), 476–492. https://doi.org/10.1016/j.ins.2021.01.010
- Authors' software: https://github.com/sissa-data-science/DADApy/tree/947c05da90dfcffa8e642bf9ce4a238286ef2edc
- Used interface: https://github.com/sissa-data-science/DADApy/blob/947c05da90dfcffa8e642bf9ce4a238286ef2edc/dadapy/clustering.py
- Documented duplicate handling: https://github.com/sissa-data-science/DADApy/blob/947c05da90dfcffa8e642bf9ce4a238286ef2edc/dadapy/base.py

We evaluated one fixed configuration on the same submitted inputs with the same scores used by the IDP benchmark. The 495 historical cases and 76 transfer cases had already been seen in the study before this comparison. The number of clusters was unavailable at fitting. All additional results are retrospective. Do not use relative timings from this multi-process run to compare methods.

## Results

`summary.csv` gives grouped ADP and IDP values, counts of valid fits and rare/exact recoveries. Raw ADP and the subsequent duplicate-handling run have identical label hashes on all 544 inputs without exact duplicates. On 27/30 CD4/CD8 inputs (one to seven duplicated rows each), raw PAk returned non-finite densities, so the authors' ADP assertion prevented a prediction. All 30 completed once exact duplicates were removed for fitting and predictions were expanded back to all original rows. Deduplication changes the empirical mass at the repeated locations. On the binary task ADP then recovered 22/30 rare populations exactly (IDP specialist 7/30), had higher rare IoU (0.9992 vs 0.9922) and lower ARI (0.9757 vs 0.9865). The other cohorts had no duplicate rows. Historical rings had 0/90 exact rare recovery and mean matched IoU zero for ADP. Thus generally strong binary recovery and high ARI need not translate to recovery of a sparse ring.

`raw/` and `dedup/` each contain input and prediction digests, labels, measured warnings and separate failure records. Means only use successful fits. Exact counts use the stated cohort denominator. For directly comparing raw, duplicate-free flow cases, use the `flow_raw_matched` rows, all from donor 1369.

## Reproduction

Use the `fixtures.zip` from the frozen IDP 0.3.0 validation release and the unchanged `external/inputs.zip` and `shell/inputs.zip` from the historical grid and transfer release. `--reviewer` points to the unpacked root of the current reviewer supplement (the folder containing `data/grid_per_case.csv` and `revision/grid/run_baselines.py`). The historical fixtures are identified both by collection hash and by per-case NPZ digest. Corresponding hashes of each transfer NPZ are verified against the published manifests before fitting.

Install DADApy at the pinned source revision and run from this directory:
```sh
python -m pip install 'dadapy @ git+https://github.com/sissa-data-science/DADApy.git@947c05da90dfcffa8e642bf9ce4a238286ef2edc'
python run_adp.py --reviewer /path/to/reviewer --fixtures /path/to/fixtures.zip --sydney /path/to/external/inputs.zip --shell /path/to/shell/inputs.zip --out raw
python run_adp.py --reviewer /path/to/reviewer --fixtures /path/to/fixtures.zip --sydney /path/to/external/inputs.zip --shell /path/to/shell/inputs.zip --deduplicate --out dedup
python verify_and_summarize.py --reviewer /path/to/reviewer --fixtures /path/to/fixtures.zip --sydney /path/to/external/inputs.zip --shell /path/to/shell/inputs.zip --out .
```

For this run, the 11 required upstream Python modules and five upstream C sources were retrieved directly at the pinned revision (file digests in `upstream_files.csv`). The five extensions were compiled from those unmodified sources using GCC with the upstream NumPy API macros; independent optional DADApy modules were not loaded. The estimator, its Python dependencies within DADApy and its compiled clustering routines were the authors' code. Python and numeric-library versions are recorded in each run's metadata. Stored predictions are rescored by an independent verification script (SciPy Hungarian matching and scikit-learn ARI), including equal-size truth classes and expansion to the original input length. No private source coordinates are duplicated in this addition.
