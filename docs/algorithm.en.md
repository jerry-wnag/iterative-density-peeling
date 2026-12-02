# IDP 0.3.0 algorithm overview

[简体中文](algorithm.md) | **English**

IDP combines density stratification, spatial gaps, and majority-backbone peeling to screen for rare geometric structures. This overview summarizes the [technical review (Chinese original)](review/IDP_0.3.0_technical_review.docx). Consult that review and the [frozen source](../idp/) for exact formulas, boundary conditions, and ablation definitions.

## Input and output

The technical review describes the input as a finite real-valued coordinate matrix `X`, with one sample per row. The output is a nonnegative integer cluster label for each row, in the original order. `fit` also returns computation statistics; `fit_predict` returns labels. Fixed coordinates, row order, and random seeds are part of the archived reproduction conditions.

Both policies assign every point. Ground truth is used only for independent scoring, not fitting. For features with different units, choose a metric and scaling consistent with the research objective first.

## Density recursion

Relative log density is estimated from third-nearest-neighbor distances and smoothed by a median over reciprocal neighbors. Local spans in the density spectrum constrain the reference blocks used to estimate bandwidths; Gaussian kernels still have support across the full axis. A candidate KDE valley must pass resampling stability checks and a density-difference guard on the neighborhood graph before recursion proceeds on the two sides.

These stability gates are algorithmic criteria; they do not automatically establish statistical significance.

## Spatial refinement

A Euclidean minimum spanning tree provides spatial candidates. Comparing bridge lengths, internal tree edges on both sides, and neighborhood scales supplies additional evidence for structures with similar densities but a spatial gap. The root-level adaptive route and leaf-level decisions have different scopes; root-level rules should not be extended arbitrarily to every density leaf.

## Two majority certificates

`archive` uses reciprocal-neighbor and external-gap conditions. It is the default operating point in the technical review.

`specialist` checks a strict-majority candidate's connectivity scale, its nearest distance to the residual, and neighborhood scales recomputed within the residual. When the certificate holds, it retains the outer boundary between the candidate and residual before processing the backbone interior. A sufficiently large residual is repartitioned using its own coordinates.

If an internal witness cannot be reproduced at the next level, that region becomes a terminal cluster. `stats.witness_fallback_labels` records the terminal cluster IDs; the output labels identify the original rows. See [`model.py`](../idp/model.py) for the interface and [`majority.py`](../idp/majority.py) for execution order.

## Evaluate the operating points separately

`archive` and `specialist` offer different trade-offs. Results are not selected retrospectively per input using ground truth, and the two outputs are not forcibly merged. Report ordinary single-cluster preservation, rare-cluster IoU, exact whole-partition recovery, and ARI separately.

Historical paired regression, new held-out scans, and synthetic noncircular shells are different evidence sets. Their counts cannot be pooled as independent samples. Import verification reaggregated reviewer scores and reran specified synthetic subsets; see the [verification record](import-status.en.md). This does not establish full real-data acceptance.
