# IDP v4.1.0 · 二维嵌套轮廓聚类

**简体中文** · [English](README.en.md) · [改进版 G2 源码](idp_v4/g2.py) · [失效边界与逐例数据](docs/g2/README.md)

新增 G2 候选边筛选，适用于各层沿弧长等距采样的完整嵌套环。指定所有环共有的内部中心后，算法在初始配对和端点修复前筛选候选，无需提供层数。原 v4 接口保持不变。

**失效边界**　等距合成样本 576/576 组完整恢复，其中 288 组只更换采样起点和点序。六类对照形状改为独立随机弧长采样后，144 组均未输出闭环。首轮距离上限仅允许 13.42% 的真实邻接通过。零跨层是实验观测，无法保证任意输入都不跨层。标签 0 表示未决。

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

## v4.0 基线（关闭端点修复）

### 快速运行

在仓库根目录使用 Python 3.10 或以上版本运行。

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

自备数据时，将 xy 换成形状为 (n, 2) 的有限坐标数组。点须互异，且不与公共中心重合。标签按输入顺序返回，恢复出的环按绝对面积由小到大编号，0 表示未决。每个环记录沿曲线排列的原始点索引。

### 算法与适用范围

保留精确角度。每个点根据弦长和方向从最近 6 个邻点中选出一对，只保留双向认可的边。提取绕中心一圈的闭环，整环剥离后重新计算邻域。端点续接已关闭。找不到新环时，剩余点保留为未决。

原始 G2 的 5,376 条邻边全部恢复。576 组九层合成点云中，194 组完整恢复全部邻边。已接纳的边中未观察到跨层或同层跳点。这些是实验结果，算法本身不保证曲线简单性或严格嵌套。

| 采样条件 | 九层全部邻边正确 |
|---|---:|
| 分段中部 64% 抖动 | 101/144 |
| 全段抖动 | 78/144 |
| 采样密度减半 | 15/144 |
| 独立均匀弧长采样 | 0/144 |

独立采样下，真实邻点可能落在互 6 近邻范围之外。本次该组没有输出闭环。[数据生成与评分代码](idp_v4/benchmark.py)

## 实验版本

v3.2.0、v3.1.0、v3.0.0、T、V、v2.0.0 及冻结版 0.3.0 均保留为实验参考。下方的接口、数据假设和评测结果属于对应的历史实验版本。

[多窗口 v3.2](radial_partial/) · [自适应邻角 v3.1](radial_v31/) · [B 版 v3.0](radial_v3/) · [T 与 V](radial_t/)

**Iterative Density Peeling** 将散点按由内向外的层序分簇。给定共同中心和层数 K，即使某一层缺了一段弧，或不同层的全局半径范围有重叠，算法仍可利用相邻角度的观测推断层号。

<a href="assets/idp-68-grid.png">
  <picture>
    <source media="(max-width: 760px)" srcset="https://raw.githubusercontent.com/jerry-wnag/iterative-density-peeling/main/assets/idp-68-grid.png">
    <img src="assets/idp-68-wide.png" width="100%" alt="第 68 号样本的 934 个点在 16、32、64 和 128 等分扇区中的等比例径向投影">
  </picture>
</a>

**第 68 号样本 · 934 个点**　每个点沿自身半径画满所在扇区，颜色越深，重叠的弧线越多。橙色十字标出共同原点。四图共用比例尺，未做径向平滑，也未按层号着色。T 版采用 **128 等分**，每个扇区为 2.8125°。[放大查看](assets/idp-68-grid.png) · [原始坐标](https://github.com/jerry-wnag/iterative-density-peeling/blob/v2.0.0/radial_v2/examples/sample68.csv)

## v3.2.0 · 多窗口层序约束

局部窗口即使缺少几层，也可以提供片段之间的相对层序。来自同一片段的观测共享层号变量，互相冲突的连接会被降权。新结果未通过一致性核验时，保留 v3.1.0 的判断。

| 10–20 层合成嵌套 | 物理层号正确率，v3.1 → v3.2 | 分簇 ACC，v3.1 → v3.2 |
| --- | ---: | ---: |
| 240 组开发样本 | 80.78% → **91.93%** | 83.47% → **92.32%** |
| 120 组同一生成机制的新种子样本 | 80.34% → **92.16%** | 83.25% → **92.27%** |

物理层号按内外层序评分，分簇 ACC 允许一对一重排标签。七类等权的层号正确率从 83.95% 提升到 85.56%。906 组强回折只接纳了 2 组新结果，120 组稀有内层和 887 个真实来源条件全部沿用旧版。

[算法与局限](radial_partial/README.md) · [710 号样本对照图](radial_partial/case710.png) · [新种子结果](radial_partial/data/new_summary.csv)

### 快速运行

在仓库根目录使用 Python 3.10 或更高版本运行。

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

角度以周为单位，返回值按输入顺序排列，层号为 1 至 K，0 表示未决。指定 `details=True` 可查看是否采用了新层序及其原因。

## v3.1.0 · 自适应邻角

对每条候选连边，算法分别向左右查找空隙。某一侧连续两个扇区没有足够的实测支撑时，该侧停止搜索。片段间的关系用于估计共同形变，再由 T 版确定物理层号。

在 120 组稀有内层合成样本上，相比固定三邻角，最佳匹配稀有簇 IoU 从 **0.6857 提高到 0.6942**，分簇 ACC 从 88.68% 提高到 88.93%。平均提升较小，部分样本有退步。[方法、局限与对照](radial_v31/README.md) · [逐例结果](radial_v31/rare.csv)

## T 版如何区分相邻密度带

**T** 模块 在建立初始参考窗口时检查相邻密度带。左右邻角都能看到分开的双带时，保留窄间隙。如果一条轨迹能解释两组点，则暂缓把它们计作两层。下图中两对点的径向间距接近，左图的点来自同一层，右图的点来自不同层。

![合成样本中同层位移与相邻双层的区别](radial_t/examples.png)

## 历史 B、V、T 版对照

| 数据与指标 | 条件数 | B · 实验版 | V · 提前占位 | T · 邻角核验 |
| --- | ---: | ---: | ---: | ---: |
| 错位遮挡 mIoU | 500 | 0.9950 | 0.9956 | 0.9956 |
| 复杂变形 mIoU | 180 | 0.6750 | 0.7103 | 0.7119 |
| 复杂变形，内层保留约 10% 后的内层 IoU | 540 | 0.1684 | 0.3768 | 0.3774 |
| 新种子，轮流稀疏内、中、外层后的稀有层 IoU | 540 | 0.1269 | 0.2879 | 0.2870 |
| 环形 OCT 九层 mIoU | 1 | 0.7317 | 0.5188 | 0.7317 |
| 环形 OCT 九层各保留约 25% 后的 mIoU | 10 | 0.6443 | 0.5188 | 0.6280 |

T 在完整九层 OCT 上恢复到 B 的水平。新种子的稀有层结果与 V 接近。OCT 条件来自同一幅扫描，不能据此推断跨患者表现。中心偏移、轮廓折返和径向次序变化都会影响结果。

在新合成稀疏样本里，12,347 对未在同一角微元出现且真值明确的候选中，局部判据对 22.35% 作出判断，其中 94.09% 正确。该覆盖率只衡量局部核验，未决窗口仍参加后续分簇。

[判据与评测口径](radial_t/README.md) · [配对结果](radial_t/paired.csv) · [局部核验](radial_t/decisions.csv)

## 版本与复现

- [二维 T 实验版](radial_t/verify.py) 使用 [V 的虚拟占位](radial_t/initial.py) 与双向邻角核验。
- [二维 B 实验版 v3.0.0](radial_v3/README.md) 提供独立安装包和[逐例验证](research/extensions/2026-12-16/README.md)。
- [v2.0.0](https://github.com/jerry-wnag/iterative-density-peeling/releases/tag/v2.0.0) 保留五层径向剥离方案。
- [冻结版 0.3.0](https://github.com/jerry-wnag/iterative-density-peeling/blob/82c4aa716ef4484e6097c0d23cedde476d455499/README.md) 的源码仍在 [idp/](idp/)。v4 安装后仍可使用旧接口。[算法说明](docs/algorithm.md) · [复现指南](docs/reproducing.md)

[MIT 许可证](LICENSE) · [第三方依赖与数据说明](docs/third-party.md)
