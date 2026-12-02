# External planar benchmarks for DBSCAN-DPC

Chen and Zhao (2025), Tables 1 and 3, report the dimensions and per-dataset adjusted Rand indices of Hou et al.’s DBSCAN-DPC. The paper identifies its source collection as Milaan Parmar’s clustering datasets. The current repository path includes a hyphen in “Clustering-Datasets.” We could match twelve of sixteen Table 1 names to labeled arrays and verify their sample, feature and class counts. We did not substitute guessed arrays for 2d4c2, Ls, DB or D13. Every included dataset was scored under both IDP policies and both coordinate treatments. File digests, commit-pinned source URLs and the published ARIs are in sources.csv.

[Chen and Zhao, score tables and inventory](https://journal.xidian.edu.cn/xdxb/EN/10.19665/j.issn1001-2400.20250801)  
[Hou et al., original method](https://doi.org/10.1016/j.patcog.2024.110772)  
[Data repository, pinned snapshot](https://github.com/milaan9/Clustering-Datasets/tree/96df4c32d3d58746c13acf8997449aa1ae54c0e1/02.%20Synthetic)

The source study searched epsilon from 0.025 through 0.040 in steps of 0.001 and k from 4 through 20 in steps of 1. The published DBSCAN-DPC scores reflect dataset-specific parameter selection. IDP uses its two frozen policies throughout. Raw Euclidean coordinates are the primary treatment. A separate unit-range sensitivity analysis maps each stored coordinate to [0,1] independently. The external study supplied no checksums for the arrays it fitted and no DBSCAN-DPC labels for these benchmark results. This comparison aligns named benchmarks and reference-class counts. It supplies neither a rerun of the original algorithm nor a matched-budget estimate.

To regenerate the original IDP assignments and per-case scores, from the root of this supplement:

```sh
PYTHONPATH=code python revision/hou_shapes/run_shapes.py --cache inputs/planar --out planar_results
```

The first run fetches the public ARFF files at their pinned versions; a later run can use the same files offline. per_case.csv has one line per shape, policy and coordinate treatment (48 lines). idp_labels.npz contains the reference vector and four prediction vectors for each shape. table.csv gives the per-shape scores, plus the equally weighted means. The aggregate DBSCAN-DPC values are reported to four decimal places in the cited source.
