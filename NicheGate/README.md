# NicheGate · 结直肠癌上皮界面的髓系与基质细胞

**2026-12-20 · Phase 0 和 Phase 1 已完成。Gate 1 未通过，正式临床外推保持关闭。** 目前可在 PC 做 Orion 的工程试验。Windows GPU 运行状态仍为未实测。

研究问题是，在同一切片或 ROI 内，当局部细胞组成相近时，髓系和基质细胞共同覆盖更多上皮边界，是否伴随更低的巢内相对 CD8 密度。三平台主系数均为负。只有 Stage III IMC 的常规调整模型通过多重校正，但保留坐标和两类细胞数的置换检验 P=0.13，且缺乏独立血管标注。现有结果不足以把特定细胞排列解释为阻挡 CD8 进入的机制。

## 先看结果

| 问题 | 当前证据 | 可打开的材料 |
|---|---|---|
| 三平台 Gate 1 | Orion 4/4、Schürch CODEX 26/35、Stage III IMC 51/52 人进入同片模型。199 次标签置换 P 分别为 0.20、0.26、0.13 | [图 1](04_figures/Phase1/01_Gate1.pdf) · [主表](03_results/01_spatial_protein_gate1/gate1.tsv) · [随访](03_results/01_spatial_protein_gate1/followup.tsv) |
| 细胞来源与空间定位 | 42 人发现、18 人复核。253 个候选中仅成纤维 COL4A2 与髓系 ITGB5 同向通过追加复核。3 个肿瘤的 8 µm HD 外带均有更多双谱系邻域 | [图 2](04_figures/Phase1/02_RNA_spatial.pdf) · [复核](03_results/02_scrna/GSE132465_replication.tsv) · [空间梯度](03_results/03_visium/gradient.tsv) |
| 患者结局 | 调整 OS 后，三个独立 CRC 转录队列中仅 GSE17538 达到 BH q<0.05。CPTAC 96 对分数 ρ=0.723，蛋白组只有 8 个 OS 事件 | [图 3](04_figures/Phase1/03_Bulk_CPTAC.pdf) · [Cox 表](03_results/04_bulk/cox.tsv) · [蛋白一致性](03_results/04_bulk/CPTAC_concordance.tsv) |
| 临床 WSI | EBI 三队列 431 人/527 片。TCGA 616 人/624 片。CPTAC 匹配 97 个蛋白组 ID/209 片，组织层面确认 0 片 | [图 4](04_figures/Phase1/04_Clinical_audit.pdf) · [五队列纳排](03_results/00_clinical/eligibility.tsv) · [终点字典](00_docs/clinical_endpoint_dictionary.md) |

[详细结果及证据边界](findings.md) · [阶段任务和停止条件](task_plan.md) · [断点恢复与验收记录](progress.md) · [原始冻结方案](00_docs/protocol_v1_frozen.md) · [方法和图注](00_docs/methods_and_sources.md)。全部图件另有 3600 × 2280、300 dpi PNG。

## 最短上机路径

1. 只复制 [Windows 交接包](NicheGate_win_cu128.zip) 到 PC 的 `I:\NicheGate`，或使用整个 [05_gpu_pipeline](05_gpu_pipeline/) 目录。压缩包共 30 个文件，包含脚本、测试、模板与清单，无 WSI、凭据或预训练权重。
2. 按 [PowerShell 操作手册](05_gpu_pipeline/PC_GPU_RUNBOOK.md) 第 1–2 节建环境，运行 `smoke`、`smoke-gpu`、`audit`。Windows x64 的 Python 3.11 和 3.12 已完成依赖解析，CUDA 真机验收以 PC 生成的 `work/smoke_gpu.json` 为准。
3. 先下载 CRC01 一对文件，共 1,842,189,077 字节。验收真实编码器、物理标尺和颜色，再考虑 40 人/41 对文件。配准审核前停在特征提取，正式外推不得绕过 Gate 1、掩膜、配准和 Gate 2。

## 本地验收与复现

工作根目录为 `/Volumes/dataset/NicheGate`。临床原始登记及逐片清理表在 [02_data/clinical_registries](02_data/clinical_registries/)，[cohort_registry.tsv](02_data/clinical_registries/cohort_registry.tsv) 共 29 条队列或检测记录，含重叠人群。外部输入只读引用。相对路径须在根目录运行。

```bash
cd /Volumes/dataset/NicheGate
export PATH="/Users/cosmos/mambaforge/envs/hcar2/bin:$PATH"
source 01_scripts/env.sh
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
python 01_scripts/10_integrity.py verify verify-inputs
python -m pytest -q 05_gpu_pipeline/tests/test_pipeline.py
python 05_gpu_pipeline/run_pipeline.py audit
```

[交付 SHA-256](03_results/SHA256SUMS_phase0_1.tsv) 覆盖 450 个项目文件，[外部输入 SHA-256](03_results/SHA256SUMS_inputs.tsv) 单列 817 项。两份清单分别校验，不相加为独立输入数。交付清单排除自身、点目录、缓存、临时文件和 work，不递归跟随外部目录软链。校验时保持原始软链可解析。故意更新交付文件后才使用 `python 01_scripts/10_integrity.py project verify` 重建。

[09_validate.py](01_scripts/09_validate.py) 是轻量检查，会刷新质控、纳排、队列登记和软件版本。整套 [reproduce.sh](01_scripts/reproduce.sh) 用于另行授权的全量复现，会重写分析结果。**本次恢复只复用已有大计算**，无需再执行该脚本。验收证据见 [136 项检查](03_results/05_qc/checks.tsv)、[本地测试](00_docs/phase01_pytest.log) 和 [解压验证](00_docs/phase01_transfer.log)。
