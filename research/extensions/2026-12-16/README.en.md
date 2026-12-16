# IDP B multilayer IoU evaluation

[简体中文](README.md) | **English**

[Per-trial scores (CSV)](IDP_B_multilayer_IoU.csv) include 892 baseline records and 2,050 thinning trials. The evaluator supplied the true layer count K to variant B, which uses adaptive error bounds. This directory archives scores and evaluation notes. The frozen 0.3.0 implementation remains unchanged.

## Main results

Baseline mIoU averaged **0.9103** over 680 equally weighted synthetic cases. After thinning layer 1, its mean IoU was **0.9122** under staggered occlusion and **0.1684** under complex deformation.

| Dataset | K | Cases | Baseline mIoU | Baseline layer 1 IoU | Thinned mIoU | Thinned layer 1 IoU | Layer 1 IoU = 1 | Layer 1 IoU = 0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Staggered occlusion | 4–8 | 500 | 0.9950 | 0.9989 | 0.9599 | 0.9122 | 1,169/1,500 | 8/1,500 |
| Complex deformation | 3–8 | 180 | 0.6750 | 0.7812 | 0.4907 | 0.1684 | 3/540 | 163/540 |
| Circular OCT | 9 | 1 | 0.7317 | 1.0000 | 0.7594 | 0.9974 | 9/10 | 0/10 |

The last two columns count thinning trials. The two synthetic groups retained an average of 21.65 and 13.43 points in layer 1, respectively. Differences in sampling and geometry may both contribute to the observed gap.

## Synthetic results by layer count

| K | Occlusion baseline mIoU | Occlusion thinned layer 1 IoU | Deformation baseline mIoU | Deformation thinned layer 1 IoU |
| ---: | ---: | ---: | ---: | ---: |
| 3 | — | — | 0.8875 | 0.3560 |
| 4 | 0.9978 | 0.8686 | 0.8200 | 0.1923 |
| 5 | 0.9979 | 0.9008 | 0.7538 | 0.1539 |
| 6 | 0.9963 | 0.9294 | 0.6334 | 0.1256 |
| 7 | 0.9958 | 0.9359 | 0.5222 | 0.0800 |
| 8 | 0.9875 | 0.9265 | 0.4334 | 0.1028 |

## OCT and additional evaluations

All OCT subsets come from the same scan with nine interpolated boundaries. The 84 three-layer subsets averaged 0.9148 mIoU and the 84 six-layer subsets averaged 0.8321. The full nine-layer scan scored 0.7317. Retaining roughly 25% of points in every layer yielded 0.6443 across ten trials. Thinning only layer 1 left 77 points in that layer. These results characterize a single scan.

The baseline records also include OCT control points (one case, 0.2547 mIoU) and terrain contours (32 cases, 0.2428 mIoU). Four terrain cases had incomplete label coverage. The 680-case synthetic average excludes all OCT and terrain records.

## Protocol and CSV fields

- Divide a full turn into 128 sectors. Attempt to assign unresolved points to the nearest measured arc after prediction.
- Select ground-truth layer 1 in advance. Randomly retain approximately 10% of its points without replacement and keep all other layers intact. Score the retained input points. Repeat three times per synthetic case and ten times for the nine-layer OCT scan.
- Use one-to-one Hungarian matching to maximize the total intersection count. Divide intersection by union for each true layer and score unmatched true layers as zero. Average over true layers within each case, then over records within each group.
- The CSV uses UTF-8 with a BOM. The first five fields jointly identify a record in the order condition, dataset, K, case ID and repetition. Remaining fields give the layer 1 point count, mIoU, layer 1 IoU, minimum layer IoU, indicators for perfect and zero layer 1 IoU, and label coverage over all points.
