# 第三方依赖与数据来源

**简体中文** | [English](third-party.en.md)

根目录 MIT License 是用户建库时已有的项目许可证，本次保持原样。它不替代第三方代码、数据和文献各自的许可或使用条件。

## 运行依赖

冻结核心只依赖 NumPy、SciPy 和 Python 标准库；运行库由使用者单独安装，仓库未复制这些项目的实现。安装配置另外使用 setuptools 构建。

研究侧可选脚本调用 pandas、scikit-learn、Matplotlib、DADApy 和 FINCH 等项目。这里保存的是项目侧配置、评分和调用脚本，没有附带这些库的源代码或安装目录。DADApy 的固定提交、论文引用与重复坐标处理口径见[协议](../research/reviewer/revision/ADP/protocol.md)；FINCH 的调用见[运行器](../research/reviewer/revision/grid/run_finch.py)。

## 未纳入的第三方方法移植

最新对照包的 `hou/README.md` 明确记载其引用的 DBSCAN-DPC 上游仓库没有标示再发行许可。因此未上传该目录的 Python 移植和相关运行器，也未下载或附带原 MATLAB 代码。结果表、论文来源、固定提交和核验记录保留，用于区分项目实测、参数敏感性和外部文献报告；它们不构成代码再发行授权。

## 测量数据

原研究的数据源包括 Sydney Urban Objects、HIPC/CytOpt 处理后的流式采集、公开形状与 Banknote 等。保留的协议中包含原发布方、固定提交、来源哈希和各组实验单位。没有将重新抽样或技术重复当作新的独立供者。

真实流式细胞逐点坐标、原始扫描、大体积混合输入包及批量预测归档未上传。公开研究中的供者编号、扫描编号和聚合分数仍在来源及结果表中，便于配对追溯；不将这些编号解释为真实个人身份。

审稿包自带的合成环、合成壳层、合成示例和结果表被保留。外部形状、测量数据的原始文件如需重拟合，应从原发布者获取并遵守相应条件。逐文件排除清单见 [source-import.json](source-import.json)。

真实输入的逐点预测/来源索引和详细 JSON 诊断轨迹在自动上传审查后进一步排除；不通过更名、压缩或编码绕过该取舍。聚合与案例级分数保留，排除项目原件在本地原 ZIP 中不变。

## CTCEHC 与 DVIOC 重建增量

2026-12-10 加入的 CTCEHC 第三方适配附有 [BSD-3-Clause 上游许可](../research/extensions/2026-12-03/ctcehc/LICENSE.upstream)，并保留归属、替代 MST 和合并规则的说明。它与此前因未核清再分发依据而排除的 Hou 方法移植不同。独立 DVIOC 重建属于项目侧实现，不能当作作者原代码。

研究依赖另含 NetworkX 与 Numba，均由使用者安装；不复制依赖库。增量的外部基准坐标、对应逐点预测，以及嵌入压缩基准坐标的脚本未再分发。真实测量逐点资料延续既有排除范围。完整文件取舍见 [SOURCE_IMPORT.json](../research/extensions/2026-12-03/SOURCE_IMPORT.json)。
