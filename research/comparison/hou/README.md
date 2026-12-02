# Hou DBSCAN-DPC 同输入直接对照

默认值直接来自 Hou 的 MATLAB 示例。固定欧氏距离、nk=11、nsample0=0.028、minpts=4，输入坐标保持各实验协议的尺度和行顺序。每份输入取 max(round(n×0.028), 5) 个近邻计算密度，不提供真值或目标类数。其原始代码允许末尾少于五个未分配点保留标签 0。本包保存原标签，计算 IoU 时只让正标签参与一对一匹配。ARI 把未分配点按一个类别计入。nk=3 是本轮针对四返回点提出的事后敏感性检查，其他值固定。作者补充材料讨论的参数搜索范围为 κ=5…20，nk=3 在该范围之外。

[原论文](https://doi.org/10.1016/j.patcog.2024.110772) · [Ca’ Foscari 作者机构记录](https://iris.unive.it/handle/10278/5081923) · [源代码的固定提交](https://github.com/LUZW1998/DBSCAN-DPC/tree/2ccbb144988cd2f10b8a2574576e0e5a2cdaf35c) · [MATLAB 示例](https://raw.githubusercontent.com/LUZW1998/DBSCAN-DPC/2ccbb144988cd2f10b8a2574576e0e5a2cdaf35c/demo_dbscan_dpc.m)

公开仓库账户为 LUZW1998。仓库自述和脚本均指明同一论文，提交记录的作者姓名为 Jian Hou，提交日期 2024-07-26，GitHub 验证为 valid。原始源代码 SHA-256 为 087d5d0c1aa17d93028d0cf3e66f52be5f9dfdd0e9471352e7dc6764311aa9ee。仓库没有标示再发行许可，此包提供独立 Python 实现和读取原始源文件的校验程序。原论文、数据集、第三方源文件均从原发布方获取。

## 文件与复现

- summary.csv 包含全部按案例等权的分组均值。direct_* 为 nk=11 默认配置，sensitivity_* 为 nk=3。regular、iid 为两类嵌套环，single 为单簇控制；direct_real 包括原三场景的 xyz 及独立列出的 xy 投影和先前流式子样。direct_new_scans 是八个新扫描。direct_external_flow 同时列 18 份全部采集与剔除 2 份旧采集的 16 份子集；两份任务表使用相同采集，供者仅三名。direct_thinned 每个点数35次源自7个场景，均为受控删点。各面板存在重叠，不能汇总成独立输入数。
- 各目录的 direct_scores.csv 保存输入成员哈希、未舍入分数、输出标签哈希。direct_labels.npz 保存所有实际预测，标签 0 表示未分配。源归档与对应分组列于 inputs.csv。所有行按固定参数实测；计算标签后才读取真值。全部指标在当前输入的每个观测上计分。
- Python 3.12、NumPy 2.3.5、SciPy 1.17.0、scikit-learn 1.8.0，精确版本见 verification.json。命令示例：`python run_direct.py --inputs inputs.zip --out reproduced --workers 2`。要复跑 direct_main，把 0.3.0 发行包的 validation/fixtures.zip 传给 --inputs，把投稿补充包 data/grid_per_case.csv 传给 --selection。该表 archive 行的 495 例全部纳入。对 nk=3 单独追加 `--nk 3`。对流式文件使用含 X 与 y 的 NPZ 目录即可。删点变体用 `python compare_thinned.py --inputs scans.zip --manifest sydney_manifest.csv --out reproduced`，与 LiDAR 分析使用完全相同的哈希排序、7 个场景、每个点数5次保留与原始顺序。
- native/native_agreement.json 和 native/native_labels.npz 为原始 MATLAB 聚类代码在 GNU Octave 9.4.0、statistics 1.7.3 下的产物。原始默认参数、核心语句、三个聚类子程序原样执行，替换数据 I/O 并将未变换的逐点输出写盘。16 个覆盖输入逐点数字标签全部与 Python 相等，包括第三方发布的 Banknote 原始标签。另将三整组（90 份嵌套环、8 个新自然扫描与 36 个流式输入）共 134 份分别交给 GNU Octave 执行原 .m 程序，全部输出与该组保存的 Python 标签文件逐点相同。扩展检查见 native_extended 目录。16 个跨域校验例与这 134 项有重叠，不合计为独立输入数。验证程序为 validate_octave.py。native_fixtures.py 用于重建16例，各输入的坐标哈希在 native_agreement.json。以 `python validate_octave.py --octave octave-cli --cases NATIVE_CASES --out native_replay` 复跑，自动下载并校验原始 .m；本机已有源文件可通过 --source 指定。
- results/external_eligibility.csv、external_hou_scores.csv 和 external_idp_labels.npz 对应 Deng 论文的外部已发表表值与本轮 IDP。Deng_source_check.csv 则直接运行 Hou。Seeds、Wine、Heart、Banknote 四个均匹配 n/d/K，数据和数值出处见下。Heart 原始坐标的直接 ARI 0.119937，与第三方印刷值 0.11 有差异；Banknote 的 1,372 个原始数字标签均完全匹配。其余三个释放文件与论文样本数、特征数或类数不符，两个文件未供下载。程序 compare_hou_external.py 在无本地缓存时自动获取固定提交并校验哈希。
- verification.json 保留原源文件、两份论文 XML 和原稿 0.3.0 六个冻结核心文件的 SHA-256。所有保存的直接标签向量已按 int64 little-endian 重新计算 SHA-256 并逐案例核对。

[Deng 等人，Tables 2–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13703416/) · [出版社版本](https://doi.org/10.3390/e28101155) · [复现实验所用固定数据发布](https://github.com/DENGZILONG0712/IHS-DPC/tree/b69ab9cdefa598fc88509e3abaed01efd522bff5)。已逐表核对出版商 XML 与 Europe PMC XML，两处表 2、表 3 的单元格内容相同。它们是同一篇论文的两个提供渠道。
