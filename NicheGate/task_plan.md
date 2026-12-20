# NicheGate · 阶段状态和放行条件

更新于 2026-12-20。当前状态为 **Phase 0、Phase 1 分析和交付完成，Gate 1 未通过。Phase 2 仅限技术试验**。未训练真实 H&E 模型，未放行任何临床预测。

## 本轮已完成

| 状态 | 工作 | 验收依据 |
|---|---|---|
| 已完成 | 冻结问题、单位、主定义、主要终点与三道门槛 | [方案](00_docs/protocol_v1_frozen.md) 及 [SHA-256](00_docs/protocol_v1_frozen.sha256)。本地事前记录，无公开注册 |
| 已完成 | Phase 0 五队列逐片审计 | [27 行纳排](03_results/00_clinical/eligibility.tsv) 和 [终点字典](00_docs/clinical_endpoint_dictionary.md)。EBI 431 人/527 片，TCGA 616 人/624 片，CPTAC 97 个蛋白组 ID/209 片 |
| 已完成，结果阴性 | Phase 1A 结构主比较与负对照 | [三个主模型](03_results/01_spatial_protein_gate1/gate1.tsv)。Orion、CODEX、IMC 分别为 4、26、51 个模型患者，置换 P=0.20、0.26、0.13 |
| 已完成 | 同区高低配对、计数模型、两套半径与带宽、几何校正、条带和随访 | [空间蛋白组结果](03_results/01_spatial_protein_gate1/) 和 [补充记录](00_docs/amendment_02.md)。保留全部非显著结果 |
| 已完成 | Phase 1B 四个单细胞数据集，候选表达及空间 RNA | [253 项追加复核](03_results/02_scrna/GSE132465_replication.tsv) 中 1 项通过。[12 张切片分区](03_results/03_visium/zones.tsv) 共 43 行。HD 三张肿瘤的近外带双谱系邻域为 25.12%、32.24%、22.29% |
| 已完成，蛋白调整证据不足 | CRC Bulk、配对蛋白和治疗结局 | [生存模型](03_results/04_bulk/cox.tsv) 中 1/3 个独立 CRC RNA OS 关联通过 BH。CPTAC 蛋白组 97 人、8 个 OS 事件，不强行拟合多变量模型 |
| 已完成 | 图件、断点修复与验收 | [四图两种格式](03_results/05_qc/figure_review.tsv) 均检查。[136 项核验](03_results/05_qc/checks.tsv) 通过。恢复完整分区表，今后 12 份齐备后原子替换 |
| 已完成，本机范围 | Windows 交接与本地工程验证 | [交接包](NicheGate_win_cu128.zip) 30 个文件，源目录与解压后各 16/16 项通过。[Windows 锁文件](05_gpu_pipeline/requirements_win_cu128.txt) 已解析，实机验收待执行 |
| 已完成 | 输出文件与外部依赖清单 | [450 项交付文件](03_results/SHA256SUMS_phase0_1.tsv) 和 [817 项外部输入](03_results/SHA256SUMS_inputs.tsv) 各自校验 |

## 后续工作和停止条件

1. **PC 验机，待连接。** [操作手册](05_gpu_pipeline/PC_GPU_RUNBOOK.md) 第 1–2 节使用独立 Python 环境。必须在 Windows 得到 sm_120、CUDA 12.8 和原生 BF16 的实测记录。合成读片、随机权重前向与图模型训练步通过后，再试一张真实 WSI。Mac 的 [I/O 结果](03_results/05_qc/mac_io.json) 为 GPU NOT_RUN。
2. **首片工程试验，尚未执行。** 先取 CRC01，验证 mpp、方向、色彩、组织覆盖、特征形状、实际批量和资源占用。41 对 Orion 文件对应 40 人，总计 72,542,286,523 字节。禁止把 CRC33 两张片拆成两个患者或用条带替代全片。四份已验 mIF 网格合计 15,349 个组织格、2,574 个界面格，仅供 [mIF 质控](03_results/05_qc/mIF_grid_QC.tsv)。
3. **配准和病理审核，尚未通过。** [配准模板](05_gpu_pipeline/manifests/registration_template.tsv) 的 41 行均待核。核实物理坐标、独立标志残差、肿瘤和非肿瘤组织范围。落实血管及肌层掩膜后方可正式评估。禁止批量置 verified=1。
4. **Gate 2，尚未检验。** 经审核的 Orion 先按患者五折，区域相关在患者内计算、患者间等权平均，2,000 次患者重抽样。均值 ≥0.30、95% 下限 >0，且超过同切分的图位置打乱和跨患者标签错配。保留同一分折的消融。不得用临床队列调模型。数值达标也不改变 Gate 1 的结论。
5. **临床放行，当前关闭。** Gate 1 需新的独立、定义合格材料满足[预设标准](00_docs/protocol_v1_frozen.md)。现有几何分析、条带、RNA 共表达和蛋白一致性不能替代。EBI 三个队列的 PFS 起点、事件与删失需核准。CPTAC 需切片级组织对应证据。暂不下载外部队列大图。
6. **Gate 3，尚未检验。** 仅在上述审核完成且模型冻结后，分别报告 TCGA 来源保留折 OS 方向、CPTAC 同向蛋白支持、MISSONI 的 PFS HR>1 且 95% 下限 >1，并排除显著反向验证。BRAF、VALENTINO 分队列。单臂预后或应答不能证明治疗获益。

完整数据和解释见 [findings.md](findings.md)。步骤和验收日志见 [progress.md](progress.md)。
