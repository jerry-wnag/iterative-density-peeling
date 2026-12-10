# CTCEHC 与 DVIOC 重建对照实验

**简体中文** | [English](README.en.md)

本目录收录 2026-12-03 两份实验增量，2026-12-10 整理并复核。保留完整的正式逐例分数和聚合结果，并提供可在仓库内复跑的合成子集。IDP 核心仍为冻结的 0.3.0，`archive` 与 `specialist` 分别保留。

## 内容与结果口径

| 材料 | 内容 |
| :--- | :--- |
| [CTCEHC](ctcehc/results/summary.csv) | 615 输入、两个设置、1,230 条拟合记录；另有重计分的 615 份 Hou 结果 |
| [DVIOC 重建](dvioc/results/summary.csv) | 40,079 条正式评分：38,849 份重建版输出、1,230 份 IDP 输出 |
| [原始坐标前沿](figures/figure1a_verified.csv) | 109 个设置，其中 108 个不提供参考簇数；known-K 单列为诊断 |
| [共同 min–max 前沿](figures/figure1b_verified.csv) | 68 个重建配置与两个固定 IDP 工作点，使用独立的比较协议 |
| [本地全输入核验记录](validation/local_full_input_verification.json) | 原完整资料上逐输入散列和存档预测的独立重计分，范围见下文 |
| [有限重放记录](validation/bounded_replay.json) | 4 个 CTCEHC 样本的两设置、同一替代 MST 的直接参考、G 的四基准及 8 个单簇样本重放 |

615 输入包括 90 个历史环、375 个单簇控制、64 个壳层、20 个扫描、30 个历史二类流式输入，以及 18 次采集各两个流式任务。来源有重叠和技术重复，不代表 615 次独立采集。原始坐标与共同 min–max 协议不可混用；后者还把 IDP 拟合种子固定为 0。

CTCEHC 是具有 BSD-3-Clause 许可的第三方适配，采用完全欧氏图的精确 Prim MST 替代原后端；`known_K` 接受参考簇数作为停止下限，属于额外信息诊断。它不代表 Ma 原作者实现的认证。见 [许可](ctcehc/LICENSE.upstream)及[原始说明](ctcehc/SOURCE_README_zh.md)。

DVIOC-R 是依据论文独立重建的两种解释，尚未完整复现作者的基准成绩。G 在 Jain、Flame、Wine 上仍不匹配论文 ARI，仅 3-Spiral 匹配。弱势重建结果不能证明原作者方法弱势。第一增量中保留的“尚无 DVIOC 数值对照”文字描述的是该阶段的状态；第二增量新增的是重建研究。见[协议](dvioc/protocol.md)、[校准表](dvioc/bench_validation.csv)及[原始说明](dvioc/SOURCE_README_zh.md)。

## 仓库内能直接复现的范围

仓库提供 529 个生成输入，成员 NPZ 保留原始字节与输入散列：90 个环、375 个单簇控制、64 个壳层。对应提供 1,058 份 CTCEHC 预测和 12,191 份 DVIOC 研究预测，全部来自生成输入。

真实扫描和细胞输入的逐点坐标、预测标签不在本目录；86 个测量输入保留逐例分数和来源指纹。外部基准坐标、相应逐点预测及嵌入其压缩坐标的 `bench_inputs.py` 未再分发，需从原发布方按其条件取得。被超时中断的单簇旧分数表由 `single_complete_scores.csv` 取代；原文件留在本地原 ZIP 中。

DVIOC 原始研究有 370 个单簇案例未保存当时的全量逐点预测；选定 8 个案例的 584 份重放预测包含在本目录。保留分数、标签散列和抽样重放，不将其称为所有 370 案例的逐点验证。

## 运行

从仓库根目录执行。研究依赖独立于核心安装，按需安装：

```bash
python -m pip install -r research/extensions/2026-12-03/requirements-research.txt
python scripts/verify_sources.py
python research/extensions/2026-12-03/verify.py
python research/extensions/2026-12-03/verify.py --predictions
python research/extensions/2026-12-03/replay_synthetic.py --case historical_fresh__ring_small_00 --out replay-extension
python research/extensions/2026-12-03/figures/plot_figure1.py
```

默认核验检查本目录文件、六个核心散列、529 个输入、1,230 条 CTCEHC 和 40,079 条 DVIOC 研究评分；`--predictions` 重新计算仓库提供的 13,249 份合成预测的指标。重放器直接调用未改动的归档实现；每例执行两份 CTCEHC 输出及 73 份 DVIOC/IDP 研究输出，并与存档散列比较。通过重复 `--case` 选择多个输入，案例清单见 [synthetic_index.csv](data/synthetic_index.csv)。输出目录必须位于本归档目录之外。

`ctcehc/` 与 `dvioc/` 下的原始批处理和审计脚本保持源字节，原命令依赖完整来源包的目录及被排除的测量材料。本仓库直接运行上述适配入口；不将原说明的全部命令视作已具备全部输入。

## 已完成的本地核验

导入前在本地完整资料上，615 输入与两项研究的来源散列全部对应；独立重计分了 1,230 份 CTCEHC、615 份 Hou、13,069 份 DVIOC 研究存档预测及 496 份基准预测。表 8–10 的 107 个数值一致，两个前沿重新汇总一致。

有限实际重跑包括：8 次 CTCEHC 适配拟合、4 次同一替代 MST 的直接参考、4 次 G 基准拟合，以及 8 个单簇样本的 584 次输出，标签或散列全部吻合。未重跑完整 40,079 次拟合。此处的全资料核验与仓库内可执行的合成核验是两个不同范围。

来源 ZIP、54 个源成员的逐文件取舍及派生资料见 [SOURCE_IMPORT.json](SOURCE_IMPORT.json)。当前文件清单见 [FILES_SHA256.json](FILES_SHA256.json)。真实数据的逐点资料延续此前自动上传审核后的排除范围，未改名或编码上传；被排除的原件仍在用户本地原 ZIP 中。
