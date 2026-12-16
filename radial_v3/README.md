# IDP v3.0.0 · 自适应多层径向聚类

**简体中文** · [English](README.en.md) · [评测明细](../research/extensions/2026-12-16/README.md)

给定共同原点和层数 K，IDP B 将二维点按由内向外的层序分簇。它适合部分角度缺测、相邻层在全局半径上有重叠的嵌套轮廓。若轮廓相对原点折返或交叉，径向层序可能失效。

## 运行示例

在仓库根目录执行以下命令。需要 Python 3.10 或更高版本。算法仅依赖 NumPy。

```bash
cd radial_v3
python -m pip install .
python example.py
python -m unittest -v test_radial
```

示例在第 3 层删去连续 12 个扇区。输出包含 628 个点标签和 12 个虚拟占位。虚拟占位不增加输入点数。

```python
import numpy as np
from idp_radial import predict

# xy 为 N×2 坐标矩阵，center 为共同原点，k 为手动指定的层数
def cluster(xy, center, k):
    x, y = (np.asarray(xy) - center).T
    turns = np.arctan2(y, x) / (2 * np.pi)
    return predict(turns, np.hypot(x, y), k=k)["labels"]
```

## 原理与接口

1. 将极角按一周 128 个扇区离散化。根据其他扇区的正径向间距估计当前扇区的容差。对间距的平方根作二分，用两组间距中位数的几何平均值确定初始截断值。
2. 以扇区弦长尺度和不含当前扇区的相邻扇区对所给出的层间距统计量限制截断值。取其一半作为径向带半宽。它是经验估计，缺乏足够证据时可为零。
3. 合并局部重叠的径向带，利用相邻扇区的层序和双向参照保留缺失层的位置。虚拟半径仅供显示。默认将未决点匹配到最近的已标实测弧。跨层等距或缺少参照时保留标签 0。

`predict(turns, radii, k, fill=True)` 接收等长一维数组，角度以周为单位，半径非负。输出保持输入顺序。

| 字段 | 含义 |
| --- | --- |
| `labels` | 最终标签 1 到 K，0 表示未决 |
| `pred` | 实测弧补标前的标签，使用 `fill=False` 时与最终标签相同 |
| `status` | 128 × K 数组，1 为实测，−1 为虚拟，0 为未决 |
| `audit["halfwidth"]` | 各扇区在输入半径单位下的经验半宽 |
| `virtual` | 由扇区下标（从 0 开始）和层号（从 1 开始）索引的显示半径 |

[核心源码](idp_radial/gap06/) 沿用实验标识 `0.6-adaptive-experiment`。发布包 `idp_radial` 的版本为 3.0.0。公开入口要求给定 K，未启用共同位移校正。根目录的安装配置仍对应冻结版 0.3.0。

## 验证与局限

从本目录执行以下命令，生成 680 组合成数据及 2,040 次第 1 层删点试验。脚本逐条核对归档 CSV 的 7 个数值字段，绝对容差为 5.1 × 10⁻⁹。

```bash
python -m pip install ".[benchmark]"
python benchmark.py --workers 4
```

| 测试集 | 原始样本数 | 原始 mIoU | 第 1 层保留约 10% 后的第 1 层 IoU |
| --- | ---: | ---: | ---: |
| 错位遮挡，4–8 层 | 500 | 0.9950 | 0.9122 |
| 复杂变形，3–8 层 | 180 | 0.6750 | 0.1684 |
| 环形 OCT，9 层 | 1 | 0.7317 | 0.9974 |

逐例按最大交集匹配后对各层 IoU 等权平均，680 组合成数据的原始 mIoU 为 0.9103。复杂变形组在稀疏化后有 163/540 次第 1 层 IoU 为零。OCT 仅来自同一幅扫描。完整结果含更多条件，见[逐例记录](../research/extensions/2026-12-16/IDP_B_multilayer_IoU.csv)。

额外的 222 条记录依赖外部输入。若已有同版 `circular.mat`（含 `interpolation` 和 `points_save`）及 `DEM--编号--0.npz`（含 `t`、`r`、`y`），可运行 `python benchmark.py --inputs /path/to/inputs --workers 4` 核对全部 2,942 条记录。发布包不分发这些原始输入。复算环境为 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0。
