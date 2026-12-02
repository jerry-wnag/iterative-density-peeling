# ADP aligned comparisons

These files contain a retrospective audit of Density Peaks Advanced (ADP in DADApy) on the frozen IDP 0.3.0 point sets. The numerical routines are by the ADP authors at [their pinned DADApy revision](https://github.com/sissa-data-science/DADApy/tree/947c05da90dfcffa8e642bf9ce4a238286ef2edc). The method is described in [d’Errico et al.](https://doi.org/10.1016/j.ins.2021.01.010). DADApy defaults are used except the stated global values of Z. All fits use seed 42, one CPU worker, and no halo. The original paper and repository describe the algorithms and installation; the IDP reviewer archive includes upstream-module digests. Inputs already exist in the frozen project releases.

- `protocol.md`, `synthetic_protocol.md`, and `thin_protocol.md` specify three successive comparisons. The synthetic extension followed the real-data extension. The thinning comparison uses the independently specified shared LiDAR stress design.
- `results/per_case.csv` contains 55 real inputs × five settings, plus the raw default duplicate controls. `synthetic/per_case.csv` covers all 529 non-real inputs × five settings. Failed raw runs on 27 duplicated binary inputs are kept. All 30 binary inputs were scored after the ADP duplicate-coordinate handling rule with predictions mapped back. This rule acts only when input coordinates repeat exactly. On every nonduplicated input, the reported dedup rows use the raw coordinates and original row order. The 64 shell inputs are a mixture of 2D sheared curves and 3D sheared surfaces.
- `summary.csv` aggregates label scores by group. Under a strict single-cluster control, only an exact full partition scores as a success. A class of minimum count is scored after globally optimal one-to-one IoU matching to non-noise predicted groups. In the event of a tied minimum, tied IoU scores are averaged. The ADP sensitivity run on regular and randomly sampled rings, false splitting of homogeneous controls, and the 2D/3D shell suite apply five common Z values; no empirical maximum has been chosen as a deployment score. All 571 overlapping default label SHA-256 digests exactly reproduce the latest reviewer supplement.
- `thin/per_case.csv` and `thin/summary.csv` correspond to the same seven LiDAR scenes × five fixed subsets per scene × three point counts used by the paired follow-up. All 315 predictions were checked independently, including the thinned-coordinate hashes. Repeatedly thinning the same scans does not increase the number of independent scans.
- All three subfolders contain point predictions in compact `labels.npz` files. `verification.json` and `thin/verification.json` give counts for the checks. `default_label_digests_matched_to_manuscript` counts verbatim agreement in numeric labels as well as equal partitions.

## Reproduction

Install the indicated DADApy revision, NumPy, SciPy, pandas and scikit-learn. Set the paths below to the validation fixtures, two transfer ZIPs, reviewer tree and shared follow-up LiDAR folder. The shared LiDAR folder contains `run.py`, its `code/` and `inputs/`. Scripts run from this folder; all paths may be absolute.

```bash
python extend_adp.py --fixtures "$FIXTURES" --external "$SYDNEY" --score-dir "$REVIEWER/revision/grid" --out results
python extend_synthetic.py --fixtures "$FIXTURES" --shell "$SHELL_INPUTS" --grid "$REVIEWER/data/grid_per_case.csv" --score-dir "$REVIEWER/revision/grid" --out synthetic
python verify.py --fixtures "$FIXTURES" --external "$SYDNEY" --shell "$SHELL_INPUTS" --prior "$PRIOR_ADP_DEDUP_PER_CASE" --out .
python extend_thin.py --lidar "$LIDAR" --out thin
python verify_thin.py --lidar "$LIDAR" --out thin
```

No biological subgroup beyond the two archived Stanford donors, no new survey and no point-set-specific parameter selection are implied by these experiments.

## Prospective acquisition comparison

The fixed author-default Z=1.65 was applied to the independent transfer extension at the Stanford and Yale centers. `acquisitions/per_case.csv` gives both raw and exact-duplicate-treated runs. On all 18 binary inputs the raw PAk density failed on repeated coordinates. On every four-subtype input the raw and coordinate-treated prediction digests agree. Raw and coordinate-treated means retain explicit completion counts. The summary excludes the two previously used acquisitions from new-file results. The six genuinely new-donor acquisitions are also reported separately and are repeated measures of one donor. Run the two scripts with the shared acquisition manifest and coordinates:

```bash
python extend_acquisitions.py --external "$FLOW_TRANSFER" --out acquisitions
python check_acquisitions.py --external "$FLOW_TRANSFER" --out acquisitions --score-dir "$REVIEWER/revision/grid"
```
