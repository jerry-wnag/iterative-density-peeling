# IDP 0.3.0 精选审稿资料

**简体中文** | [English](README.en.md)

本目录保留冻结实现、分数表、几何生成器、项目侧复核脚本和合成重放数据。原始审稿包的说明及完整清单分别保存在 [SOURCE_README.md](SOURCE_README.md) 和 [SOURCE_SHA256SUMS.txt](SOURCE_SHA256SUMS.txt)，均保持原字节。

当前目录排除了四个非合成逐点预测/来源索引 NPZ：ADP raw/dedup 标签、Hou shapes 标签和 Sydney 2738 索引。自动上传审批曾将其中的广泛真实研究预测归档认定为潜在越界材料，因此这些文件均未加入仓库提交。它们不影响核心安装、分数重聚合、合成几何检查和两组合成重放。

`SHA256SUMS.txt` 是针对当前精选目录生成的新校验清单；原始完整清单仍可用于本地原 ZIP。`reproduce.py` 核对当前目录清单后重算同一批 CSV，算法源码和评分逻辑均未改动。原始说明中需要被排除 NPZ、真实坐标或外部实现的流程，仍需从原包或上游取得相应条件。

已验证的仓库运行命令见[复现指南](../../docs/reproducing.md)，逐成员取舍见[来源清单](../../docs/source-import.json)。两个合成示例和两份合成 fixture ZIP 保留，真实逐点数据未纳入。
