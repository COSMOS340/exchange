# HCAR2 OpenMM Step 64 运行摘要

本次核对的是这台 Windows PC 上 WSL Ubuntu 的 OpenFF Sage 2.3.0 / MMFF94 正式批次，使用 RTX 5070 Ti 的 OpenMM 8.6.1 CUDA。批次记录为 2026-11-29 11:11:18 至 2026-11-29 12:11:33（北京时间），本次回传核对时间为 2026-11-29T13:04:18+08:00。

三套正式结果各生产 5 ns，步长 2 fs，每 10 ps 写一帧。以下状态以同批次的运行日志、完整 DCD、配对的起末 PDB 和现有分析文件为依据。三个配体的 DCD 均完整读取，末帧与对应末结构在 PDB 舍入精度内一致。短跑小样和更早的 GAFF 批次未纳入本目录。

| 体系 | 本批状态 | 实际生产长度 | DCD 帧 | 本机耗时 | 接触占比 | RMSF | 缺失项或报错 |
|---|---|---:|---:|---:|---|---|---|
| apo | 未开始（按计划复用上批对照） | — | — | — | 不适用，无配体 | 本批未生成 | 本批无 apo 日志或输出，未安排重新模拟 |
| niacin | 完成 | 5 ns | 500 | 19 分 48 秒 | 已修正 | 已修正 | 无缺失，退出码 0 |
| DMF | 完成 | 5 ns | 500 | 20 分 53 秒 | 已修正 | 已修正 | 无缺失，退出码 0 |
| MMF | 完成 | 5 ns | 500 | 19 分 29 秒 | 已修正 | 已修正 | 无缺失，退出码 0 |

上批 apo 对照单独保留。核对了原 DCD 的 500 帧和 SHA256，生产长度为 5 ns。上批 apo RMSF 使用原始残基编号，无配体接触统计。完整轨迹与分析文件见[上批 Release](https://github.com/COSMOS340/exchange/releases/tag/hcar2-openmm-step64-results-20261129)。

## 分析版本与编号

源仓库提交为 `5c60e8ffb233c70e38e54dc92d1c6e7cab73863f`。实际执行并分析的本地 `run_md.py` 的 SHA256 为 `eff65d697c9e13706c982dfb3a45c488babf11597e8f886416ec8156add1793c`，与同批执行记录和完整结果包一致。

脚本按序列位置将源 PDB 的残基 8–304 与轨迹拓扑对应，逐一校验残基名称，导出 PDB 也保留原始编号。RMSF 的横轴使用原始编号；三个接触占比表使用校验过名称的七个位点。两项均从同一批原轨迹独立复算比对。

OpenFF Interchange 提示该力场有虚拟位点参数，MDAnalysis 提示 DCDReader 接口将变更。三套日志均有完成标记，无运行报错。配体逐原子电荷及完整检查记录可在同批 Release 查看。

## 本目录文件

- [md_run.log](md_run.log) 为这次正式批次的日志。逐行检查后确认只有技术数据，未发现需遮盖的凭证或私人路径。
- `tables/` 含三个体系各自的现有汇总表和接触占比 TSV。
- `figures/` 含三个体系的 RMSD、Rg、RMSF 主要 PNG。
- 完整 DCD、PDB 和逐残基 RMSF 数组由[本批完整 Release](https://github.com/COSMOS340/exchange/releases/tag/hcar2-openmm-step64-sage-results-20261129)单独提供。

本次处理仅核验及复制既有文件。
