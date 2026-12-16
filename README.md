# IDP v3.0.0 · 自适应多层径向聚类

[中文简介与示例](radial_v3/README.md) · [English](radial_v3/README.en.md) · [B 版源码](radial_v3/idp_radial/) · [逐例验证](research/extensions/2026-12-16/README.md) · [上一版 v2.0.0](https://github.com/jerry-wnag/iterative-density-peeling/releases/tag/v2.0.0)

在共同原点和层数已知时，B 版通过 128 个扇区的自适应径向带与层号占位恢复嵌套轮廓。请在 `radial_v3/` 下运行 `python -m pip install .` 和 `python example.py`。下方保留冻结版 0.3.0 的使用说明。

---

<p align="center">
  <img src="assets/idp-banner.svg" alt="IDP — Iterative Density Peeling" width="960">
</p>

# IDP 0.3.0

**简体中文** | [English](README.en.md)

**Iterative Density Peeling · 迭代密度剥离**

**关键词：** 迭代密度剥离 · 密度对比 · 稀疏簇恢复 · 密度不均衡 · 点云聚类 · 最小生成树 · 近邻分析 · 可复现研究。

面向密度不平衡点云中的稀有几何结构筛查：先寻找可重复的密度分层，再检验空间间隙；当严格多数主干满足几何证书时，将其剥离，在余集上重新估计邻域和分区。

[快速开始](#快速开始) · [算法概览](docs/algorithm.md) · [复现指南](docs/reproducing.md) · [技术审核稿](docs/review/IDP_0.3.0_technical_review.docx) · [来源与验证](docs/import-status.md) · [新增实验](research/extensions/2026-12-03/README.md)

**冻结实现 0.3.0 · Python ≥ 3.10 · NumPy + SciPy**  
两个工作点分别保留。核心源文件与审稿补充包、最新对照复核包中的三处副本逐字节一致。

## 两个互补工作点

| 工作点 | 主要取向 | 审核稿描述的机制 |
| :--- | :--- | :--- |
| **archive** | 默认工作点，侧重普通单簇的完整性 | 严格多数分量中每点的两条近邻关系均互惠，再检查对外间隙 |
| **specialist** | 侧重稀有结构恢复 | 使用树上的距离与密度证书，保留已确认的外部边界并递归检查主干内部 |

两个工作点分别保留，由使用者选择。两者都输出全部输入点的硬分区，不提供专门的噪声拒收标签。稀有簇恢复与普通单簇完整性需要同时评价；单个 ARI 数字不足以反映这项权衡。

## 算法流程

1. **密度递归**：从局部近邻尺度估计对数密度，以重采样复核 KDE 谷底，检验密度分层。
2. **空间补判**：在原坐标的欧氏最小生成树上，检查桥长与两侧内部尺度。
3. **多数主干剥离**：在证书成立时提交主干，从余集自身重新计算邻域与分区。

核心位于 [`idp/`](idp/)，默认使用 `archive`，通过参数选择 `specialist`。本次整理未修改核心公式或执行逻辑。

## 快速开始

在仓库根目录安装：

```bash
python -m pip install .
python examples/quickstart.py
```

```python
import numpy as np
from idp import fit, fit_predict

square = np.array([[0., 0.], [0., 1.], [1., 0.], [1., 1.]])
X = np.vstack((square, square + [12., 0.]))
labels = fit_predict(X, seed=42)  # 默认 archive
result = fit(X, seed=42, policy="specialist")
print(result.labels)
print(result.stats.residual_refits)
```

`X` 为有限实数矩阵，返回标签保持输入行顺序。`fit` 同时返回本次计算统计，`use_spr=False` 可用于关闭多数剥离的计算消融。安装包名为 `idp-spr-integrated`，导入模块名为 `idp`。

## 验证与复现

```bash
python scripts/verify_sources.py
python -m unittest discover -s tests -v
python research/reviewer/reproduce.py --output manuscript_scores.json
python research/reviewer/check_shell_geometry.py
```

审稿分数重聚合仅需 Python 标准库；几何检查和正常拟合需要 NumPy、SciPy。六层环配对消融与残差机制追踪的完整命令见[复现指南](docs/reproducing.md)。

2026-12-02 导入验证包括：15 个六层环的 60 次配对拟合、58 个合成输入的 73 组机制配对（146 次拟合），以及全部 64 个壳层几何诊断。六层环的全部 30 份正常输出与归档预测逐点编号一致；存档失败也照常保留。未重跑全量 1,614 输入、全部真实数据或第三方算法。

## 研究边界

IDP 用于所选度量下有可观测密度或空间结构的点集。坐标缩放会改变邻域和桥长；同一实体内的采样梯度也可能造成误切。硬分配输出不能直接用作背景噪声拒收。

审核稿同时保留历史配对比较、新留出扫描和非圆形嵌套壳层结果。非圆形壳层试验中，各比较设置均未完整恢复最稀有层；不能将历史规则环的表现推广到任意嵌套流形。完整成绩、失败类型和本次验证范围分别见[审稿资料](research/reviewer/README.md)、[最新对照材料](research/comparison/README.md)和[导入验证记录](docs/import-status.md)。

## 目录

```text
.
├── README.md
├── README.en.md
├── pyproject.toml      # 0.3.0 原始安装配置
├── idp/                # 六个冻结核心模块
├── examples/           # 最小调用示例
├── tests/              # 合成样例逐点标签回归
├── scripts/            # 来源及哈希核验
├── docs/               # 算法、复现、来源及验证记录
├── assets/             # 首页图形
└── research/
    ├── reviewer/       # 精选紧凑审稿补充资料
    └── comparison/     # 最新对照复核的精选记录与脚本
```

## 许可证与资料

保留建库时已有的 [MIT License](LICENSE)。第三方代码、数据和文献各自的许可须独立核对，不因本仓库的许可证而取得再分发授权。真实流式细胞坐标、原始扫描和大体积测量归档未纳入；对照包中的 Hou 方法移植与相关运行器因尚未核清再分发依据而未上传。[逐文件取舍](docs/source-import.json)记录原包哈希、来源路径和排除原因。

## 2026-12-10 新增实验

[CTCEHC 与 DVIOC 重建对照](research/extensions/2026-12-03/README.md)已补入：完整正式逐例分数、协议、实现、两张经验前沿的 CSV/SVG/PDF 和有限重放记录。IDP 0.3.0 六个核心模块未改动。

该增量含 529 个生成输入及其 13,249 份预测，可在仓库内重计分和选择案例重放。完整来源上的本地核对还覆盖了测量输入，但真实扫描和细胞逐点坐标、预测未上传；两种核验范围在增量说明中分别列出。
