# IDP V2 · Five-layer radial peeling

[简体中文](README.md) · v2.0.0

This standalone module assigns 2D points to five nested layers using a supplied origin and fixed coordinate units. The root package remains the frozen IDP 0.3.0 implementation.

From the repository root, run the following commands. The verification environment used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

```bash
cd radial_v2
python -m pip install -r requirements.txt
python radial_virtual.py examples/sample68.csv --out out --arcs
python -m unittest -v test_virtual
python benchmark.py --workers 2
```

Use columns turn,r for polar coordinates in clockwise turns from the positive x axis. For Cartesian x,y with positive y up, supply the center using --origin X0 Y0. An optional id column must be unique. The Python entry points are fit_polar(turn, radius) and fit_xy(points, origin). The final assignments are result.labels or the cluster column in labels.csv.

The method refines both radial boundaries at 32, 64, 128 and 256 sectors. A missing inner or outer band can reserve a slot without adding a point. Across 16 offsets, the first pass requires unanimity for layers 1 and 5. The second requires a strict majority for layers 2 and 4. Remaining points receive layer 3. Disputed assignments use nearby undisputed candidates, followed by fragment calibration. The separate local majority experiment is excluded.

The radial half-width is 0.05 and the propagation distance is 0.125. The method does not estimate the origin, rescale input or infer the number of layers. Sharp bends can trigger incorrect reservations, and short gaps can go undetected. Cases without an eligible undisputed anchor raise an error.

|Synthetic cases|Correct / total|Pooled clustering accuracy|Mean ARI|
|---|---:|---:|---:|
|Earlier 943|548,057 / 616,685|88.87%|0.7933|
|Additional 120|69,510 / 81,222|85.58%|0.7193|
|Combined 1,063|617,567 / 697,907|88.49%|0.7850|
|Reference 68, separate|832 / 934|89.08%|0.7699|

Accuracy uses one-to-one label matching per case, then pools points. ARI averages over cases. The benchmark reproduces the additional 120 synthetic cases across six families. Ordered layer accuracy uses the original label numbers. The earlier 943 cases include development examples and are reported as historical results. Their archive is excluded. These results do not establish performance on real data or unknown layer counts.

The regression tests use baseline.py as the five-layer control without virtual slots. The frozen root implementation is independent of that control.
