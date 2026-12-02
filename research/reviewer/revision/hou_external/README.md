# External partition check for Hou et al.

Deng et al. cite Hou, Lin, Yuan and Pelillo (2024) as reference 35 and report their baseline as DBSCAN-DPC. The Deng repository identifies one released output vector for this method, on Banknote. Its other published vectors concern FDPAN and RMDPC. We selected Banknote on that basis. The repository does not provide a callable implementation of the named comparator. The results below score Deng's archived partition and newly run frozen IDP policies on the same observations. They supply an external check on a relatively balanced, four-feature classification dataset, outside the nested point-cloud benchmark. The classes have 762 and 610 rows.

[Hou et al., original method](https://doi.org/10.1016/j.patcog.2024.110772)  
[Deng et al., source experiment, Sections 5.2–5.3 and Tables 3–5](https://doi.org/10.3390/e28101155)  
[Data and published labels, pinned revision](https://github.com/DENGZILONG0712/IHS-DPC/tree/b69ab9cdefa598fc88509e3abaed01efd522bff5)  
[UCI Banknote Authentication, Lohweg (2012)](https://doi.org/10.24432/C55P57)

## Data and evaluation

The feature matrix and truth vector come from the keys `full_data` and `true_label` in `banknotefed.pkl`. Deng's reference runner reads these keys, retaining row order. The published MATLAB array `label_c` in `prelabelv_dbscan_dpc_banknote.mat` contains 1,372 positive integer labels (1–20) and covers every point. With no per-row identifiers on the published predictions, we use the order supplied by the release. We checked the features against the canonical UCI file. All 1,372 class labels match in order after adding one to UCI's codes. All four feature values match exactly on 1,371 rows. Row 294 differs in feature 2 by 2.8e-9. Both IDP policies use Deng's version of the coordinates. All 11 sets of identical coordinates have a single common prediction within the set in the released DBSCAN-DPC partition. The upstream data and prediction digests, feature and truth hashes, and checks are recorded in audit.json.

Deng et al. describe grid optimization using reference scores and give the Banknote setting as (11, 0.028, 4). The released files do not establish the data transformation for their DBSCAN-DPC run. IDP uses seed 0, no target cluster count, and both frozen policies. The primary calculation uses the released features directly. Standardizing each feature to zero mean and unit population variance provides a scaling sensitivity check. The partition scorer from the reviewer supplement applies the manuscript's one-to-one matching and strict coverage conventions. All IoU values for Banknote refer to its smaller class of 610 observations.

The archived partition gives ARI 0.115225, smaller-class matched IoU 0.195082 and Hungarian accuracy 0.180758. The corresponding IDP results for either policy are ARI 0.008067 and smaller-class IoU 0.032787 in raw coordinates and ARI 0.003060 and smaller-class IoU 0.032787 after standardization. No partition fully recovers the smaller class. Deng et al. print ARI 0.11 and accuracy 0.18. Their Table 4 prints NMI 0.46; their released nmi.m uses arithmetic entropy normalization, for which rescoring the vector gives 0.368681. Geometric normalization gives 0.467151. The origin of the NMI discrepancy is unverified. The manuscript comparison uses the common label-based ARI and IoU scores.

## Reproduction

From the extracted reviewer supplement run:

```sh
python revision/hou_external/run_banknote.py --supplement . --out banknote-replay
```

The script retrieves the two source files at the pinned Git revision and a third, independent UCI row-order reference, checking SHA-256 before parsing. Alternatively, put the two public repository files under their original names and the UCI reference under `uci.txt` in a directory and pass `--inputs PATH`. The source repository declares no software or data license; the supplement contains the scoring script, derived scores, diagnostics and locally generated IDP labels. The upstream predictions and input files are retrieved from their publishers.

