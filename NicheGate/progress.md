# NicheGate · 断点与验收记录

## 2026-12-20 暂停前

- 根目录为 `/Volumes/dataset/NicheGate`。本地分析使用 [env.sh](01_scripts/env.sh) 与 [serial.py](01_scripts/serial.py)，OMP_NUM_THREADS=4，依次执行。环境为 macOS 15.5 arm64、Python 3.11.15、R 4.5.2、PyTorch 2.8.0。[版本表](00_docs/software_versions.txt) 和 [逐步运行记录](00_docs/runs.tsv) 保留早期尝试。空 stdout 的旧日志不作为成功凭据。
- 20:47:07 已有完整 Visium 运行，20:47:30 生存分析结束，20:50:02 追加配受体复核结束，20:51:11 候选正交检查结束，20:52:17 图件写出，20:52:18 第一版验收结束。早期 [smoke.log](00_docs/smoke.log) 的 9 项测试属于适配前版本。
- 20:53 起的再次复现先完成登记、空间蛋白和单细胞，最后一条成功的重分析记录为 20:56:13 单细胞步骤。随后 [final_reproduction.log](00_docs/final_reproduction.log) 停在 GSE280318 P1CRC。停止时旧脚本在每张切片完成后覆盖汇总表，导致 zones.tsv 仅有首份切片的 5 行、82 列。完整的其余结果仍在。

## 断点恢复

1. 检查已有脚本、结果、图、清单和各轮日志。没有调用全量复现、重新分割、重算置换、单细胞原始矩阵处理、Visium 重分析或 Cox 重拟合。原始数据湖仅只读引用。
2. 对照 `.cache/zones_before.tsv`。P1 的 5 行、82 个已有字段逐值相同。完整快照包含 12 张切片、43 行、84 列，三张 HD 肿瘤均标为 smoothed_epithelial_24um_Otsu。排除名称相近、使用作者分区的 [author_zones_audit.tsv](03_results/03_visium/author_zones_audit.tsv)。保存中断副本 `.cache/zones_interrupted.tsv` 后原子恢复 [zones.tsv](03_results/03_visium/zones.tsv)。恢复表 SHA-256 为 `24dd2322490aa8ed2cb4dc3712cdca32ce11c891ff0e540d6002f60484c29ff2`。
3. 用三份地图的 signed、co、cd8 向量复核分区计数、双谱系邻近比例和 CD8 标注。独立核对 8 张肿瘤的 6 类梯度、180 行邻近统计和 9 个候选分区分母。修改 [03_visium.py](01_scripts/03_visium.py)，要求 5+3+4 张切片齐全、分区唯一才替换汇总表。
4. [快照比对](03_results/05_qc/repeatability.tsv) 的 7 项 SHA-256 一致。gate1、lr_screen 和 cox 反映暂停前后续计算与较早快照的一致性。zones 是快照恢复。候选复核、HD 定位和 CPTAC 候选汇总是同一产物的完整性比较，不能算成七次独立复现。
5. 扩充 [09_validate.py](01_scripts/09_validate.py) 的临床、空间、主终点和样本量断言。验收脚本按原统计脚本处理 `[Not Available]` 等缺失编码，保证 CPTAC 临床分母为 95 例、8 个 OS 事件。新建 [五队列纳排](03_results/00_clinical/eligibility.tsv)，保留原始逐片表。冻结方案 SHA-256 为 `30fda3468a69e4dee954860aa7f6c813edd27b0ba855f1e40a5f34396abee327`。

## 本轮验收证据

| 范围 | 检查结果 | 记录 |
|---|---|---|
| 分析 | 136/136 项通过，登记 29 条队列/检测记录。门槛和阴性结果保留 | [日志](00_docs/phase01_validate.log) · [明细](03_results/05_qc/checks.tsv) |
| 图件 | 4 张 3600 × 2280、300 dpi PNG 及 4 份单页 PDF。逐图查看 PNG 和 PDF 渲染，核对图 1 的分母、回归及置换，图 2 热图、配对和梯度，图 3 患者、事件和 HR，图 4 纳排与来源分折。未见遮挡、重叠或裁切，保留原图 | [图件检查](03_results/05_qc/figure_review.tsv) |
| Windows 依赖 | 目标 x86_64-pc-windows-msvc，仅用二进制包索引解析。Python 3.11 为 65 包，3.12 为 66 包。PowerShell 8 段通过语法解析，未在 Windows 命令行执行 | [版本锁](03_results/05_qc/windows_dependency_check.tsv) · [静态检查](00_docs/phase01_static.log) |
| CPU 自动测试 | 原目录 16/16 通过，含合成端到端、患者隔离、负对照、标签防泄漏、缓存与断点下载、OOM 模拟重试、坐标顺序、临床锁及失败路径 | [pytest](00_docs/phase01_pytest.log) |
| 读片 | Mac 独立测试依赖在 `.cache/wsi-test`。实际用 OpenSlide、tifffile/Zarr 和 pylibCZIrw 读合成分块 TIFF、条带 TIFF、CZI。1 个 spawn 进程通过，未加载预训练权重 | [mac_io.json](03_results/05_qc/mac_io.json) |
| 交接包 | 30 个文件、122,589 字节。CRC 和解压字节校验通过，带中文和空格的隔离目录再次 16/16 通过。清单审计、首对与全量预览均通过，未执行下载 | [交接日志](00_docs/phase01_transfer.log) · [打包脚本](01_scripts/11_pack_windows.py) |
| PC 实机 | 两次尝试既有 SSH 路径均超时。本机 Tailscale 状态 Stopped。未更改网络配置，未向 PC 上传，Windows、5070 Ti、真实切片、预训练权重、四进程吞吐和显存峰值均未实测 | [末次连接日志](00_docs/phase01_pc_access.log) |

## 交接和校验

[压缩包](NicheGate_win_cu128.zip) SHA-256 为 `54cbfb3fb57eb5ae35ea6e4cbe485fc434300022a13eaec4d9cb6139b53c8aaa`。带到 PC 后仅按[手册](05_gpu_pipeline/PC_GPU_RUNBOOK.md)第 1–3 节起步。首次运行优先记录 smoke_gpu.json，读取 CRC01 前先看验机结果。Gate 1 未通过，临床外推继续关闭。

本地运行 `python 01_scripts/10_integrity.py verify verify-inputs` 可重复校验。项目清单含 450 个文件，外部输入清单含 817 个文件，各自 0 mismatch。项目清单不收录自身、隐藏缓存与 work。输入校验另有[日志](00_docs/phase01_input_verify.log)。重新打包或修改文件后必须明确生成新快照，先保留当前验收证据。
