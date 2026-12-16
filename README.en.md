# IDP v3.0.0 · Adaptive multilayer radial clustering

[English guide and example](radial_v3/README.en.md) · [简体中文](radial_v3/README.md) · [B source code](radial_v3/idp_radial/) · [Evaluation](research/extensions/2026-12-16/README.en.md) · [Previous release v2.0.0](https://github.com/jerry-wnag/iterative-density-peeling/releases/tag/v2.0.0)

Given a common origin and layer count, variant B recovers nested contours with adaptive bands and reserved layer ranks across 128 sectors. Run `python -m pip install .` and `python example.py` inside `radial_v3/`. The frozen 0.3.0 guide follows.

---

<p align="center">
  <img src="assets/idp-banner.svg" alt="IDP — Iterative Density Peeling" width="960">
</p>

# IDP 0.3.0

[简体中文](README.md) | **English**

**Iterative Density Peeling**

**Keywords:** iterative density peeling · density contrast · rare-cluster recovery · density imbalance · point-cloud clustering · minimum spanning trees · nearest neighbors · reproducible research.

Screening for rare geometric structures in point clouds with imbalanced sampling densities. IDP first seeks reproducible density layers, then checks spatial gaps. When a strict-majority backbone satisfies the geometric certificate, it is peeled away and neighborhoods and partitions are recomputed on the residual points.

[Quick start](#quick-start) · [Algorithm overview](docs/algorithm.en.md) · [Reproduction guide](docs/reproducing.en.md) · [Technical review (Chinese original)](docs/review/IDP_0.3.0_technical_review.docx) · [Provenance and verification](docs/import-status.en.md) · [New experiments](research/extensions/2026-12-03/README.en.md)

**Frozen implementation 0.3.0 · Python ≥ 3.10 · NumPy + SciPy**  
Both operating points are retained. The core modules are byte-identical across three copies in the reviewer supplement and the latest comparison package.

## Two complementary operating points

| Operating point | Primary emphasis | Mechanism described in the technical review |
| :--- | :--- | :--- |
| **archive** | Default; emphasizes preservation of ordinary single-cluster inputs | Requires both nearest-neighbor relations of every point in a strict-majority component to be reciprocal, then checks the external gap |
| **specialist** | Emphasizes rare-structure recovery | Uses tree-based distance and density certificates, retains established outer boundaries, and recursively checks the backbone interior |

The user selects an operating point; both are maintained separately. Both assign every input point to a hard partition, with no dedicated noise-rejection label. Rare-cluster recovery and ordinary single-cluster preservation must be assessed together; a single ARI value does not capture this trade-off.

## Algorithm flow

1. **Density recursion**: Estimate log density from local neighborhood scales and use resampling to check KDE valleys before accepting a density split.
2. **Spatial refinement**: Check bridge lengths and within-component scales on a Euclidean minimum spanning tree in the original coordinates.
3. **Majority peeling**: Commit a backbone when its certificate holds, then recompute neighborhoods and partitions from the residual points themselves.

The core is in [`idp/`](idp/). The default policy is `archive`; select `specialist` with the `policy` argument. Repository preparation preserved the core formulas and execution logic.

## Quick start

Install from the repository root:

```bash
python -m pip install .
python examples/quickstart.py
```

```python
import numpy as np
from idp import fit, fit_predict

square = np.array([[0., 0.], [0., 1.], [1., 0.], [1., 1.]])
X = np.vstack((square, square + [12., 0.]))
labels = fit_predict(X, seed=42)  # archive is the default
result = fit(X, seed=42, policy="specialist")
print(result.labels)
print(result.stats.residual_refits)
```

`X` is a finite real-valued matrix; output labels follow the input row order. `fit` also returns operation statistics. `use_spr=False` disables majority peeling for a computational ablation. The distribution name is `idp-spr-integrated`; the import name is `idp`.

## Verification and reproduction

```bash
python scripts/verify_sources.py
python -m unittest discover -s tests -v
python research/reviewer/reproduce.py --output manuscript_scores.json
python research/reviewer/check_shell_geometry.py
```

Reaggregating the reviewer scores requires only the Python standard library. Geometry checks and clustering require NumPy and SciPy. Full commands for the paired six-layer-ring ablation and residual-mechanism trace are in the [reproduction guide](docs/reproducing.en.md).

Verification performed during the 2026-12-02 import includes 60 fits in a paired ablation on 15 six-layer rings, 73 mechanism pairs on 58 synthetic inputs (146 fits), and geometry diagnostics for all 64 shell inputs. All 30 normal-arm predictions in the six-layer replay match the archived per-point label IDs. Known failures remain in the records. The full 1,614-input release cohort, all real-data fits, and third-party algorithms were not rerun.

## Research scope

IDP targets point sets with observable density or spatial structure under the chosen metric. Coordinate scaling changes neighborhoods and bridge lengths, and sampling gradients within one entity can cause over-splitting. Hard assignments do not directly provide background-noise rejection.

The technical review retains historical paired comparisons, new held-out scans, and noncircular nested-shell results. On the noncircular shells, none of the compared settings completely recovered the rarest layer; historical regular-ring performance should not be generalized to arbitrary nested manifolds. See the [reviewer materials](research/reviewer/README.en.md), [latest comparison materials](research/comparison/README.en.md), and [import verification record](docs/import-status.en.md) for results, failures, and verification scope.

## Repository layout

```text
.
├── README.md
├── README.en.md
├── pyproject.toml      # Original 0.3.0 installation configuration
├── idp/                # Six frozen core modules
├── examples/           # Minimal usage example
├── tests/              # Per-point regression on synthetic examples
├── scripts/            # Source and hash verification
├── docs/               # Algorithm, reproduction, provenance, verification
├── assets/             # Homepage artwork
└── research/
    ├── reviewer/       # Curated compact reviewer materials
    └── comparison/     # Selected records and scripts from the latest comparison
```

## License and materials

The [MIT License](LICENSE) added when the repository was created is retained. Third-party code, data, and publications require separate checks of their own terms; this repository's license does not grant redistribution rights over them. Real cytometry coordinates, original scans, and bulk measurement archives are omitted. The Hou method port and related runners are withheld because their redistribution basis has not been established. The [file-level selection record](docs/source-import.json) lists original archive hashes, source paths, and exclusion reasons.

## Experiment increment checked on 2026-12-10

The [CTCEHC and independent DVIOC reconstruction comparisons](research/extensions/2026-12-03/README.en.md) add canonical per-case scores, protocols, implementations, CSV/SVG/PDF frontier materials and bounded-replay records. The six IDP 0.3.0 core modules are unchanged.

The increment supplies 529 generated inputs and 13,249 predictions for in-repository rescoring and selected-case replay. The full local source audit also checked measured inputs; measured scan/cell coordinates and point predictions remain withheld. These two verification scopes are distinguished in the increment overview.
