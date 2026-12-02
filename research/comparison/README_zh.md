# IDP 0.3.0 · 同输入算法对照与真实数据迁移复核

研究对象为已发布的 archive 与 specialist 两种固定策略。四页中文报告给出了主要数字、具体误分和论文表述建议。这里的输出是研究复核，不覆盖投稿原文件。压缩包包含可以配对的逐例结果和代码。日期为 2026-12-02。

## 结果导航

- **自然扫描。** lidar/fresh/summary.csv 与 per_scan.csv 是新增 8 个此前未用且具名实例不重复的悉尼前景场景。manifest.csv、audit.csv 和 protocol.md 记录纳入规则及全部排除原因。natural_target_stages.csv 与 region_trace.json 是已出分后对最小物体的诊断。只使用前景 XYZ，来自同一次采集项目。
- **受控稀疏化与误切。** lidar/results/summary.csv 包含原 12 景和其中 7 景 × 5 次抽点 × 3 种保留数量。分母共享来源场景。paired_scores.csv 另有两大类流式和单簇控制的 HDBSCAN 小邻域对照。旧十景的 10/10 与本次 7 景重新抽点的 33/35 使用不同实验单位。scikit-learn 口径中 min_samples 计入点自身。
- **流式。** flow/external/scored/summaries.csv 的 novel_acquisitions 是未用的 16 次样本采集，new_donor 是供者 1349 在两个中心各 3 次技术重复。old_acquisitions 明确标出两份旧采集，保留以便核实。flow/paired 与 flow/audit_results 给出相同旧细胞上跨版本的逐例及失败门槛。详见 flow/README.md。
- **ADP 与 Hou。** adp/ 记录 DADApy 三组或五组全局参数、精确去重与回填及全部失败。hou/ 区分作者示例设置、额外小邻域敏感性与外部已发表表格；含 Python 移植、Octave 检验、输入和标签指纹。hou/DVIOC.md 是尚未建立 DVIOC 同输入数值比较的来源记录。
- **指标。** ARI 涵盖全部点，噪声作同一标签；最小类 IoU 用非噪声预测群与真值作一对一总 IoU 最优匹配，拒分点保留在真值分母，同点数并列时取平均。称“最小类完整”需 IoU=1，称“整分区完整”要求全点标签与真值一一对应。二者在流式和嵌套环尤其容易混淆。
- **来源。** 悉尼大学 Sydney Urban Objects；CytOpt 作者发布 HIPC 采集；DADApy 提交 947c05da90dfcffa8e642bf9ce4a238286ef2edc；Hou 示例提交 2ccbb144988cd2f10b8a2574576e0e5a2cdaf35c。各子包含 DOI、来源、筛选脚本及哈希。
  
## 本地复核

本轮使用 Python 3.12、NumPy 2.3.5、SciPy 1.17.0、pandas 和 scikit-learn 1.8.0。需要 ADP 的拟合命令另需按 support/reference_ADP.md 安装上述固定 DADApy 作者实现及依赖。只检查已有分数无需 DADApy。以本包顶层为当前工作目录，以下命令可各自运行。

    python lidar/verify.py
    python lidar/run.py
    python lidar/stress_shape.py
    python lidar/audit_targets.py --fresh
    python lidar/fresh/diagnose_regions.py
    python lidar/fresh/score.py
    python flow/verify_external.py --help
    python hou/run_direct.py --inputs lidar/fresh/inputs.zip --out rerun_hou_8
    python adp/extend_adp.py --fixtures support/fixtures.zip --external lidar/inputs/scans.zip --score-dir support --out rerun_adp_55
    python adp/extend_synthetic.py --fixtures support/fixtures.zip --shell lidar/inputs/deformed_shells.zip --grid support/grid_per_case.csv --score-dir support --out rerun_adp_synthetic

复查官方 LiDAR 归档可依次执行 python lidar/fresh/get_source.py 和 python lidar/fresh/prepare_remaining.py。后者沿用旧研究的行回连函数，下载归档时校验其 SHA-256；新增扫描的实际拟合输入已在包内。更多流式、ADP 及 Hou 命令见各目录的 README。SHA256SUMS.txt 可用于核验解包内容。涉及观测对象的报告均为描述性配对结果。
