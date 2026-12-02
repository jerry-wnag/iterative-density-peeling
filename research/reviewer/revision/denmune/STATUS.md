# Execution status

The inventory-only run verified fixture fingerprints, then selected 445 of 495 historical inputs. It includes all 90 rings, all 30 CD4/CD8 subsamples, and 325 planar single-cluster controls. Of the 50 excluded controls, 20 have ten features and 30 are planar with no more than 20 observations, insufficient for the fixed k=20 query. No projections were applied.

The authors' native implementation, pinned in protocol.md, was invoked without labels. Its import failed at ngtpy before any predictions. treelib is also absent from the runtime; the configured package index could not supply ngt. No DenMune scores exist for this run. The third-party clean-room rewrite is a different implementation and was not substituted.

Repository and pinned source: https://github.com/scikit-learn-contrib/denmune-clustering-algorithm/blob/a023e9283d7ea11af2d3e6dadae1c54e3b90528c/src/denmune.py
