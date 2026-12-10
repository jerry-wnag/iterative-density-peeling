# IDP 0.3.0 与 DVIOC 的论文公式重建对照（2026-12-03）

**结论限定**：DVIOC 指按 Li, Kou, Mi 2025 年论文公式与 Algorithm 1 独立实现的两种解释，非作者 MATLAB 源码。作者原文 4 个基准的成绩没有完全复现（见 bench_validation.csv），不应把以下数值当成原版 DVIOC 的最终结果。IDP 核心未修改，六份源码与上一轮归档 SHA-256 一致。原文 DOI: 10.1016/j.neucom.2025.130866。

## 1. 实际运行

- 4 个同名公开基准，使用论文 Table 2 参数，120 种实现解释×4 = 480 次重建拟合；IDP 两种模式各测试 raw/minmax，共16次。公开坐标版本的维数、点数、类别数匹配，不保证与作者原始文件逐字节一致。
- 615 个与上一轮 CTCEHC 对照逐输入哈希相同的案例：90 历史环、375 单簇、64 壳层、12+8 自然 LiDAR、30 历史 CD4/CD8、18 次流式采集各二类和四亚型（其中16次此前未用采集）。
- 在 529 个合成/控制输入上对两种重建解释共给68组 min-max 配置，86 个真实输入给12组历史选参/论文代表设置；全部输入另运行3个 raw 配置。累计 38,849 次 DVIOC 重建拟合和 1,230 次 IDP min-max 拟合，共40,079条正式评分。重复技术采样不是独立采集。
- 370 单簇案例的首批运行在末尾超时，保留完整评分及哈希，未落盘逐点标签；5 个未完成案例全部重新运行。245 个案例的13,069份存档预测独立重算全部指标并核对哈希；8个按案例名哈希选定的单簇复跑，584份预测哈希及指标逐项一致。不是全量独立复跑。原始不完整评分文件保留用于追踪；正式汇总用 single_complete_scores.csv。

## 2. 主要结果

同一 Min–Max 坐标上，IDP archive/specialist 的环最小类 IoU 为 0.466667/0.798789，完整 39/63 of 90；单簇完整 367/214 of 375。68 个 DVIOC 重建配置的最佳平均环 IoU 为 0.172944（G,g=.8,l=.02,k=5，环覆盖0.148151），每输入按真值择优平均 IoU 上界 0.216979，均无完整稀有层。按历史两轴离(1,1)最近选出的 G,g=2,l=.6,k=10 得到环 IoU 0.137090、单簇262/375。N,g=2,l=0,k=10 单簇375/375但环IoU=0；故不能说 IDP 支配所有重建配置。

论文代表性参数 G,g=.22,l=6,k=10（来自2circlesnoise）在12景 LiDAR 的小类IoU 0.442371，高于同样 min-max 的 IDP specialist 0.395833；在64壳层为0.116173，高于 IDP 0.091329。其全覆盖率分别 0.784430、0.737907。IDP原始米制坐标的12景分数0.7656、8景0.5958高于其 min-max 结果0.3958、0.1875；不要混淆归一化与算法收益。对照算法按各自正常预处理的比较可查 raw 列与原研究包。

四亚型上 IDP 仍失败（16次新增采集ARI约0.0062），DVIOC 重建版存在部分改善，但不代表完全复现原作者方法。真实二分类中 IDP 通常更高，逐例并非全胜。按面板择优或逐例择优属于用真值的诊断，不是可部署成绩。

## 3. 文件与复现

将此前 `IDP_0.3.0_对照数据与复核代码.zip` 解压到 `source/`，`IDP_CTCEHC_Hou_comparison_20261203.zip` 解压到 `prior/`，本包解压到与二者平级的 `experiment/`。运行命令前请备份现有 results。Python 依赖见 environment.txt。`bench_inputs.py` 可重建公开基准的三份坐标及 sklearn Wine，`validate.py` 为实现解释校准，`run.py` 为同输入拟合，`audit_summary.py` 为独立计分/哈希验证。完整重跑单簇建议分批，并按输出合并，不要受单次执行时限影响。

```
cd experiment
python validate.py
python run.py --groups regular iid shell --out rerun/rings_shell --workers 4
python run.py --groups single --out rerun/single --start 0 --count 50 --workers 4
# 后续 --start 50,100,...350；每批独立 --out。
python run.py --groups lidar12 lidar8 --focused focused.json --out rerun/lidar --workers 4
python run.py --groups cd4cd8 --focused focused.json --out rerun/flow_hist --workers 4
python run.py --groups external_binary external_four_subtypes --focused focused.json --out rerun/flow_ext --workers 4
python audit_summary.py
```

`results/historical_front.csv` 两轴对照，`summary.csv` 全部配置及面板汇总，`best_panel_rare_diagnostic.csv` 逐面板事后择优，`oracle_diagnostic.csv` 逐输入各指标独立择优（并非同一配置），`idp_specialist_pairwise.csv` 配对胜平负，`audit.json` 审计范围。`protocol.md` 记录实现歧义与缩小真实数据网格的决策。`bench_validation.csv` 论文四基准校准结果。原文中不清楚的规则不能用此实现的弱势来证明原版 DVIOC 弱势。未修改用户论文或 GitHub 仓库。
