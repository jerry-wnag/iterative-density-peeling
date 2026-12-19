# IDP v4.1.0 · Nested planar contours

[简体中文](README.md) · **English** · [G2 source](idp_v4/g2.py) · [Failure cases and paired data (Chinese)](docs/g2/README.md)

Use the optional G2 filter for complete nested contours sampled at equal arc-length intervals within each layer. Supply a center inside every ring. The filter applies before pair selection and endpoint repair. The original v4 API remains available.

**Failure boundary.** The filter recovered all nine rings in 576 regular synthetic trials, including 288 trials with new starting phases on the same shapes. It returned **no rings in 144 independent random sampling trials**. Only 13.42% of true edges met the initial length cap. Zero observed cross-layer edges does not establish a general guarantee. Irregular spacing, gaps, a misplaced center or closely spaced layers can cause missed rings or wrong links. A zero label means unresolved.

```bash
python -m pip install ".[benchmark]"
python -m unittest -v idp_v4.test_g2
python -m idp_v4.g2_benchmark iid > iid.csv
```

```python
from idp_v4.g2 import predict, contours
from idp_v4.benchmark import generate

xy, *_ = generate(6, 14, sample="regular")
labels = predict(xy, center=(0, 0))
rings = contours(xy)
print(len(rings), (labels == 0).sum())  # 9, 0
```

## v4.0 baseline without endpoint repair

### Quick start

From the repository root with Python 3.10 or newer

```bash
python -m pip install .
python -m unittest -v idp_v4.test_v4
python -m idp_v4.benchmark > results.csv
```

```python
from idp_v4 import predict, contours
from idp_v4.test_v4 import g2

xy, _, _ = g2()
labels = predict(xy, center=(0, 0))
rings = contours(xy)
print(len(rings), (labels == 0).sum())  # 9, 0
```

Replace the example with a finite array of shape (n, 2) containing distinct points. Provide a common interior center distinct from the samples. Labels follow input order. Positive labels sort recovered rings by increasing absolute area. Zero means unresolved. Each ring contains ordered input indices.

### Method and limitations

Keep exact angles. Each point chooses a pair among its six nearest neighbors using chord length and direction. Retain mutual choices, peel closed components winding once around the center and rebuild the graph. Endpoint repair is disabled. Open fragments remain unresolved when no new ring closes.

G2 recovered 5,376 of 5,376 edges. In 576 synthetic nine-layer cases, 194 recovered every edge. No cross-layer edges or skipped neighbors were observed among accepted connections. These are empirical results. The solver does not certify geometric simplicity or nesting.

| Sampling | All nine rings exact |
|---|---:|
| Stratified, central 64% | 101/144 |
| Full-bin jitter | 78/144 |
| Half density | 15/144 |
| Independent uniform arc length | 0/144 |

Independent draws can leave a true neighbor outside the mutual six-neighbor graph. No rings were returned in this last group. [Generator and scoring](idp_v4/benchmark.py)

## Experimental versions

v3.2.0, v3.1.0, v3.0.0, T, V, v2.0.0 and the frozen 0.3.0 are retained as experimental references. Their interfaces, data assumptions and benchmarks apply to those versions only. The examples below use the experimental APIs.

[Multi-window v3.2](radial_partial/) · [Adaptive v3.1](radial_v31/) · [B v3.0](radial_v3/) · [T and V](radial_t/)

**Iterative Density Peeling** assigns points to ordered layers around a supplied center. It takes the layer count K as input and uses observations at nearby angles to handle missing arcs and overlapping radial ranges.

<a href="assets/idp-68-grid.png">
  <picture>
    <source media="(max-width: 760px)" srcset="https://raw.githubusercontent.com/jerry-wnag/iterative-density-peeling/main/assets/idp-68-grid.png">
    <img src="assets/idp-68-wide.png" width="100%" alt="Sample 68 projected into 16, 32, 64 and 128 angular sectors at a common scale">
  </picture>
</a>

**Sample 68 · 934 points.** Each point traces an arc at its measured radius across one sector. The orange cross marks the common origin. Darker arcs indicate more overlap. All four views use the same scale and no layer labels or radial smoothing. T uses **128 sectors** (2.8125° each). [Enlarge](assets/idp-68-grid.png) · [Source coordinates](https://github.com/jerry-wnag/iterative-density-peeling/blob/v2.0.0/radial_v2/examples/sample68.csv)

## v3.2.0 · Multi-window layer ordering

Partial windows can contribute relative layer positions even when several layers are missing. A shared variable connects observations from the same fragment. The solver downweights conflicting connections and keeps the v3.1.0 result if the new assignment fails consistency checks.

| Synthetic contours with 10–20 layers | Rank accuracy, v3.1 → v3.2 | Clustering ACC, v3.1 → v3.2 |
| --- | ---: | ---: |
| 240 development cases | 80.78% → **91.93%** | 83.47% → **92.32%** |
| 120 new cases from the same generators | 80.34% → **92.16%** | 83.25% → **92.27%** |

Rank accuracy preserves physical layer order. Clustering ACC allows a one-to-one label permutation. Across seven equally weighted panels rank accuracy rose from 83.95% to 85.56%. The new assignment was accepted in only 2 of 906 strong-fold cases and none of the 120 rare-layer or 887 real-data conditions.

[Methods and limitations](radial_partial/README.md) · [Case 710](radial_partial/case710.png) · [New-seed results](radial_partial/data/new_summary.csv)

### Quick start

Run from the repository root with Python 3.10 or later.

```bash
python -m pip install "numpy>=1.23" "scipy>=1.10"
python -m unittest -v radial_partial.test_partial radial_v31.test_adaptive radial_t.test_t
python -m radial_partial.example710
```

```python
import numpy as np
from radial_partial import predict

def cluster(xy, center, k):
    x, y = (np.asarray(xy) - center).T
    turns = np.arctan2(y, x) / (2 * np.pi)
    return predict(turns, np.hypot(x, y), k=k)
```

Angles are in turns. Predictions follow input order, from 1 to K, with 0 for unresolved points. Use `details=True` to inspect the fallback decision.

## v3.1.0 · Adaptive angular support

IDP checks for a gap on both sides of a proposed connection. Each side stops after two consecutive sectors without supporting measurements. The resulting fragments guide deformation correction before T assigns physical layer numbers.

On 120 synthetic cases with a sparse inner layer, best-match rare IoU changed from **0.6857 to 0.6942** versus the frozen three-sector limit. Clustering ACC changed from 88.68% to 88.93%. The gains are small and vary by case. [Methods, limitations and scores](radial_v31/README.md) · [Per-case results](radial_v31/rare.csv)

## How T checks adjacent bands

The **T** module checks the initial reference windows. Two bands that reappear on both sides support separate layers. If a single trajectory explains both groups, T defers counting them as separate layers. In the synthetic examples below, similar radial gaps arise from motion within one layer (left) and from two distinct layers (right).

![Two similar gaps with different layer assignments](radial_t/examples.png)

## Earlier B, V and T comparisons

| Condition and metric | Trials | B · experimental | V · deferred slots | T · angular checks |
| --- | ---: | ---: | ---: | ---: |
| Staggered occlusion, mIoU | 500 | 0.9950 | 0.9956 | 0.9956 |
| Complex deformation, mIoU | 180 | 0.6750 | 0.7103 | 0.7119 |
| Complex deformation, inner-layer IoU at 10% retention | 540 | 0.1684 | 0.3768 | 0.3774 |
| New seeds, sparse-layer IoU across inner, middle and outer thinning | 540 | 0.1269 | 0.2879 | 0.2870 |
| Circular OCT, nine layers, mIoU | 1 | 0.7317 | 0.5188 | 0.7317 |
| Circular OCT, nine layers at 25% retention each, mIoU | 10 | 0.6443 | 0.5188 | 0.6280 |

T matches B on the full nine-layer scan. Sparse-layer performance on new seeds is close to V. All OCT trials use one scan, so they cannot establish generalization across patients. Incorrect centers, folds and changes in radial order can degrade performance.

On new sparse synthetic inputs, 12,347 unambiguous candidate pairs did not co-occur in a sector. The local check decided 22.35% of these pairs, with 94.09% accuracy among decisions. Deferred windows still participate in downstream clustering.

[Paired results](radial_t/paired.csv) · [Decision audit](radial_t/decisions.csv) · [Method notes in Chinese](radial_t/README.md)

## Versions

- [Experimental 2D T](radial_t/verify.py) builds on [V's slot initialization](radial_t/initial.py).
- [Experimental 2D B v3.0.0](radial_v3/README.en.md) includes an installable package and [benchmark records](research/extensions/2026-12-16/README.en.md).
- [v2.0.0](https://github.com/jerry-wnag/iterative-density-peeling/releases/tag/v2.0.0) contains the five-layer method.
- [Frozen 0.3.0](https://github.com/jerry-wnag/iterative-density-peeling/blob/82c4aa716ef4484e6097c0d23cedde476d455499/README.en.md) remains in [idp/](idp/). The legacy import remains available in v4. [Algorithm](docs/algorithm.en.md) · [Reproduction guide](docs/reproducing.en.md)

[MIT license](LICENSE) · [Third-party dependencies and data](docs/third-party.en.md)
