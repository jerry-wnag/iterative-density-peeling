# IDP v3.0.0 · Adaptive multilayer radial clustering

[简体中文](README.md) · **English** · [Evaluation](../research/extensions/2026-12-16/README.en.md)

Given a common origin and a layer count K, IDP B clusters 2D points in radial order. It targets nested contours with missing arcs and overlapping global radius distributions. Folds or crossings relative to the origin may break the assumed ordering.

## Quick start

Run from the repository root with Python 3.10 or later. Inference requires only NumPy.

```bash
cd radial_v3
python -m pip install .
python example.py
python -m unittest -v test_radial
```

The example removes 12 consecutive sectors from layer 3. It returns 628 point labels and 12 virtual slots. Virtual slots never add points.

```python
import numpy as np
from idp_radial import predict

def cluster(xy, center, k):
    x, y = (np.asarray(xy) - center).T
    turns = np.arctan2(y, x) / (2 * np.pi)
    return predict(turns, np.hypot(x, y), k=k)["labels"]
```

## Algorithm and API

1. Divide a turn into 128 sectors. For each sector, split the square roots of positive radial gaps from other sectors into two groups. The geometric mean of the two median gaps sets an initial cutoff.
2. Cap the cutoff using the sector chord scale and a K-dependent spacing statistic from adjacent pairs that exclude the current sector. Half the cutoff gives the empirical radial half-width. It can be zero when evidence is insufficient.
3. Merge overlapping bands, propagate layer order bidirectionally and reserve missing ranks. Virtual radii are for display only. By default, unresolved points inherit the nearest labeled measured arc. Cross-label ties and missing references retain label 0.

`predict(turns, radii, k, fill=True)` accepts equal-length vectors of angles in turns and nonnegative radii. Output labels follow input order.

| Key | Meaning |
| --- | --- |
| `labels` | Final labels 1 through K, with 0 for unresolved points |
| `pred` | Labels before arc transfer, equal to final labels when `fill=False` |
| `status` | 128 × K array with 1 observed, −1 virtual and 0 unresolved |
| `audit["halfwidth"]` | Empirical sector half-widths in original radial units |
| `virtual` | Display radii keyed by zero-based sector and one-based layer |

The [original B engine](idp_radial/gap06/) retains its internal identifier `0.6-adaptive-experiment`. The package version is 3.0.0. The public API requires K and leaves common displacement correction disabled. The root installation still targets frozen IDP 0.3.0.

## Verification and limitations

From this directory regenerate 680 synthetic cases and 2,040 layer-thinning trials. The script checks all seven numeric result fields against the CSV with absolute tolerance 5.1 × 10⁻⁹.

```bash
python -m pip install ".[benchmark]"
python benchmark.py --workers 4
```

| Dataset | Cases | Baseline mIoU | Layer 1 IoU after retaining about 10% of layer 1 |
| --- | ---: | ---: | ---: |
| Staggered occlusion, 4–8 layers | 500 | 0.9950 | 0.9122 |
| Complex deformation, 3–8 layers | 180 | 0.6750 | 0.1684 |
| Circular OCT, 9 layers | 1 | 0.7317 | 0.9974 |

Maximum-intersection matching followed by equal weighting of layers within each case gave a baseline mean of 0.9103 across 680 synthetic cases. The thinned first layer scored zero in 163 of 540 complex-deformation trials. OCT measurements use a single scan. See the [per-trial scores](../research/extensions/2026-12-16/IDP_B_multilayer_IoU.csv) for additional conditions.

The remaining 222 records require external files. With the original `circular.mat` (fields `interpolation` and `points_save`) and `DEM--ID--0.npz` files (arrays `t`, `r`, `y`), run `python benchmark.py --inputs /path/to/inputs --workers 4` to verify all 2,942 records. These inputs are excluded from the release. Reference environment used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.
