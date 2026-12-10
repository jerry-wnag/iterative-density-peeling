# IDP 0.3.0：近期同行方法补充对照（2026-12-03）

本包是之前 `IDP_0.3.0_对照数据与复核代码.zip` 的增量。将 ctcehc/ 解压到该包的根目录，再运行 `python ctcehc/compare.py`、`python ctcehc/verify.py`、`python ctcehc/score_audit.py`。原 IDP 及 Hou 数据没有改动。本包不含重复的原始数据。

## 方法与公平性

- Ma et al. (2021), CTCEHC, DOI: 10.1016/j.ins.2020.12.016。
- 参考独立实现： https://github.com/lukaszbrzozowski/msts/blob/main/mst_clustering/CTCEHC/__init__.py （取得的 blob SHA 88774ae94e72d4580c01aa8e040baf0ae0155417）；MST 后端源文件 blob SHA 063638f2a4c28f82a349107781f7f3e62de9c3f5。该独立实现用于 https://doi.org/10.1007/s00357-024-09483-1 。此处并非 Ma 原作者 C++ 代码。后端 quitefastmst 不可用，因此以完全图精确 Prim 替换；同权边的选择及顺序可能与原后端不同。保留公开实现的 Stage 3 行为：存在符合约束 II 的边即继续合并，实际选距离最短者，未改成只从符合约束的边中选择。
- fixed_K1 是将公开实现的停止下限固定为 1，不传真值簇数；known_K 提供真值簇数作为停止下限（不保证最终恰好 K 簇），是额外信息条件，不等同于未知 K 的部署比较。
- 615 输入：90 历史多层环、375 单簇、30 历史 CD4/CD8、64 变形壳层、12+8 悉尼留出/新增前景扫描、36 流式输入（18 次采集，每次两任务，其中 16 次此前未用采集）。这些输入来自同一历史包，存在共享来源，不是 615 个独立采集，也不是新的盲测。两种设定共 1230 次拟合。
- Hou DBSCAN-DPC：使用上轮固定默认 nk=11, nsample0=0.028, minpts=4 的保存标签，不宣称本轮重新拟合。上轮原 MATLAB 代码的核验见旧包 hou/native_extended/native_agreement.json。当前重新核对输入哈希、预测标签哈希与全部 615 项评分。
- IDP 的对比值来自旧包已归档结果及稿件，不声称本轮重新运行 IDP。无源码变更、无针对数据调参。
- ARI 使用全点；最小类 IoU 和宏 IoU 使用总 IoU 最优的全局一对一匹配，未匹配类置零；Hou 的非正标签不参与匹配但仍在分母。单簇完整保留要求所有点属于同一簇。两种 CTCEHC 输出均为全覆盖。
- 初次优化移植与直接参考比较出现不一致，修正树重心并列顺序、路径求和方向和 Stage 2 距离方向后全量重跑。修正后的四项选定输入与 NetworkX 直接参考逐点相等；这是同一替代 MST 上的交叉检查，不是对原作者实现或原 MST 后端的认证。浮点并列/替代 MST 仍可能影响结果。无正式速度结论。

## 文件

- compare.py：公开实现行为移植与批处理。
- verify.py：直接 NetworkX 参考核验。
- score_audit.py：独立指标计算及哈希核对。
- results/scores.csv、predictions.npz：1230 次 CTCEHC 拟合。
- results/independent_rescores.csv、summary.csv：同输入 CTCEHC 与 Hou 分数汇总。
- results/reference_audit.json、score_audit.json：移植核验与全量评分检查。
- audit2.log、run2.log：修正后运行日志。

DVIOC (Li, Kou, Mi, Neurocomputing 2025, DOI 10.1016/j.neucom.2025.130866) 仍未取得完整可核验的公式、伪代码或源码；无数值对照。公开摘要不足以确定密度、代表点合并、LOF 微簇约束与模糊分配的完整细节，不以近似算法充当 DVIOC。
