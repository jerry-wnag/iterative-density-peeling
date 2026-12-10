# 安装与复现

**简体中文** | [English](reproducing.en.md)

所有命令以仓库根目录为当前目录，适用于 PowerShell 和常见终端。拟合只使用坐标、工作点与种子；真值用于事后评分和诊断。

## 安装与最小示例

```bash
python -m pip install .
python examples/quickstart.py
python -m unittest discover -s tests -v
python scripts/verify_sources.py
```

核心依赖由原始 `pyproject.toml` 声明：Python ≥ 3.10、NumPy、SciPy。测试从两个归档合成示例的原始清单读取拟合种子，分别核对两个工作点的逐点标签，保留其中不完全正确的预测作为回归参考。

本次本地验证环境为 Windows、Python 3.13.5、NumPy 2.1.3、SciPy 1.15.3。原研究的部分数值实验使用 Python 3.12、NumPy 2.3.5、SciPy 1.17.0。不同版本或点序不应直接假定逐编号相同；本次已执行子集的结果见[验证记录](import-status.md)。

## 从存档分数重算论文表格

```bash
python research/reviewer/reproduce.py --output manuscript_scores.json
python research/reviewer/revision/ablation/verify_scores.py
```

第一条只需 Python 标准库，检查当前精选审稿目录的 SHA-256 清单（完整原始清单另存 SOURCE_SHA256SUMS.txt）、配置面板完整性和历史汇总，输出未舍入 JSON。第二条校验两张 0.3.0 配对消融表。这里校验的是已有分数及其内部对应关系，不是重新拟合全量输入。

## 重新生成壳层并核对几何

```bash
python research/reviewer/check_shell_geometry.py
```

在 64 个原始种子下生成非圆形合成壳层，核对最小层和全分区的距离与 MST 尺度诊断。这是独立几何检查，不计作 64 次 IDP 拟合。

## 六层环配对消融

```bash
python research/reviewer/revision/ablation/run_ablation.py --source . --fixtures research/reviewer/revision/ablation/six_regular_fixtures.zip --output outputs/replay-six --workers 2
```

15 个合成输入 × 两个工作点 × 开启或绕过余集基础重算，共 60 次拟合。正常分支的 30 个标签数组须与原始存档逐点、逐编号一致，配对初始分区也须一致。绕过分支仍保留主干剥离及自身证书检查；它与 `use_spr=False` 的“关闭整个剥离”消融不同。

本次重放的正常分支中，两种策略整例精确均为 14/15；绕过分支分别为 archive 0/15、specialist 15/15。复现通过与真值完全恢复是两种不同检查，不能混用。

## 残差机制追踪

```bash
python research/reviewer/revision/mechanism/trace_residual.py --source . --paired research/reviewer/revision/ablation/per_case.csv --fixtures research/reviewer/revision/mechanism/selected_synthetic_fixtures.zip --out outputs/replay-mechanism
```

58 个合成输入、73 个指定输入与工作点组合，共 146 次拟合。包含全部 44 个已选 specialist 退化案例及六层环配对。它们是事后机制诊断的指定样本，不是新的独立盲测。本次重放的 73 行案例诊断和 114 行余集事件与原记录一致；浮点比较容差为 `1e-12`。

## 图表和扩展分析

```bash
python -m pip install -r requirements-research.txt
python research/reviewer/figures/plot_manuscript.py --output-dir outputs/plots
```

上述可渲染历史图 1 和图 3；图 2 的测量坐标需按[审稿说明](../research/reviewer/README.md)另行获取。本次导入没有重新渲染图或重跑第三方算法。DADApy ADP、FINCH 及真实数据运行器的额外依赖和原始数据条件见各研究协议，不属于核心安装依赖。

## 最新对照包的范围

`research/comparison/` 保留 12 月 2 日的协议、分数与项目侧分析脚本，并排除了原始坐标、批量预测归档和未核清许可的第三方方法移植。原包说明描述的是完整 ZIP，不能作为当前精选目录的无条件运行承诺。全量真实数据重拟合仍需原始 ZIP 或上游原始数据及匹配的清单。

审稿目录有一份与根目录相同的冻结 `code/idp/` 快照，作为原始版本的参考快照；上述拟合命令通过 `--source .` 明确选择根目录的生产源码。其他重复来源及取舍见 [source-import.json](source-import.json)。

图 2 及非合成逐点标签的再评分还需要原包中的 Sydney 索引或相应预测 NPZ；这些文件经本次取舍未加入仓库。原始说明与原始清单均另存 SOURCE_ 文件，避免把当前精选清单误认为完整原包清单。

## 新增对照实验

```bash
python research/extensions/2026-12-03/verify.py
python research/extensions/2026-12-03/verify.py --predictions
python research/extensions/2026-12-03/replay_synthetic.py --case historical_fresh__ring_small_00 --out replay-extension
```

可在仓库内核验 529 个生成输入与 13,249 份预测；选择案例可重跑 CTCEHC、DVIOC 重建及两种 IDP 策略。依赖、原始脚本与适配入口、测量输入和外部基准的排除范围见[增量说明](../research/extensions/2026-12-03/README.md)。
