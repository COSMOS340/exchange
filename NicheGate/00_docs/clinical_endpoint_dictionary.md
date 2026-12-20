# 临床终点、样本对应与可用性 | 2026-12-20

## 患者、切片和来源

[原研究 PMID 39788558](https://pubmed.ncbi.nlm.nih.gov/39788558/) 的 Methods、Figure 1 描述、正文与 [S1 原包](https://pmc-oa-opendata.s3.amazonaws.com/PMC11717494.1/PATH-265-198-s001.zip) 的临床表及补充方法均已核对。与 [EBI S-BIAD1407](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD1407) 的 [CRC_files.json](https://www.ebi.ac.uk/biostudies/files/S-BIAD1407/CRC_files.json) 逐片连接。保留工作表一基行号 `sheet_row`，列名见 `02_data/clinical_registries/S1_columns.tsv`。清理表每行是一张切片，以 `cohort + patient` 为临床单位，不能把重复的患者结局送入 Cox。患者可同时有两种材料。所有仅有推测的时间单位保持原值，严禁跨队列直接合并。原始压缩包、提取表、方法、正文另存 `02_data/sources`。

| 队列 | 发布患者 / 片 | PD 与数字时间 | 再限大于零 | 再限严格原发灶候选 | OS 可用数值及死亡标志 |
|---|---:|---:|---:|---:|---:|
| MISSONI |90 / 115|59 / 82|59 / 82|50 / 51|59 / 82|
| BRAF |165 / 234|141 / 199|141 / 199|125 / 127|142 / 201|
| VALENTINO |176 / 178|175 / 177|174 / 176|0 / 0|175 / 177|
| 合计 |431 / 527|375 / 458|374 / 457|175 / 178|376 / 460|

`reported_pair` 复现文中总数，包含零时间。文中称这些是治疗前标本，S1 对相同数量的筛选仍有预治疗、拼写冲突和未标注切片。总数吻合无法证明入选 ID 或时点完全一致。`observed_pair` 要求严格正时间。`primary_candidate` 进一步限 P、准确匹配 Non-treated，MISSONI 还要求 ICI 和 FFPE 可用。OS 列独立于 PD 筛选。标本的可用性、研究时点、疾病初诊部位均不能替代该张切片的取材部位。

| 字段 | 解释与动作 |
|---|---|
| `pd`，`death` | 1 分别指进展标志阳性、死亡，0 分别指无记录进展、存活。空缺保持未知。个体在无进展记录后死亡可能发生在随访截点以后。禁止用两个标志的逻辑或补造复合事件。 |
| `pfs`，`os`，`os_met` | 分别为候选治疗线 PFS、对应 OS、诊断转移病后的 OS。保留 S1 数值。现有材料不足以核定全部单位、复合事件与删失，`origin`、`unit_likely` 为候选解释。|
| `pd0_dead`，`pfs_gt_os` | 前者标记明确 PD=0 而死亡，后者标记两项均有数值且 PFS 超过相应 OS。缺失也会使比较不成立，仍须查看原字段。 |
| `site_basis`，`timing` | 切片名、原工作表或缺失的证据来源，以及部位对应的原样时点。`Pre-terated` 等拼写未擅自更正。 |
| `bytes`，`attribute_bytes` | 分别为文件清单 size 和属性表记录。BRAF 有 12 个冲突，实际拉取前复核，保留两个来源。 |
| `unit_confirmed`，`composite_event_confirmed`，`pfs_release` | 均为假。两级 `clinical_release` 也保持 0，`event` 留空。临床人员需获得字段单位、日期起算、死亡是否纳入、末次评估及删失字典，然后落实到独立副本。 |

### MISSONI

- `missoni_clean.tsv` 按末尾下划线前的 ID 回连，P 共 76 片 / 75 人，M 共 39 片 / 34 人。原表 B 列 60 例用 ICI，25 例未用，5 例未知。C 列有伊匹木单抗联合纳武利尤单抗 30 例、纳武利尤单抗联合 BMS-986016 16 例、纳武利尤单抗 14 例。D、E、F 依次为免疫治疗 PD、PFS、最佳疗效。G 为截至填表时死亡，H 从诊断转移病、I 从 ICI 开始计算 OS。J 列名含 Censoring 但为连续数值，保留为 `raw_OS_censoring`，不得用作 0/1 事件。
- 59 例 ICI 有 PD 与 PFS，17 例进展、14 例死亡，1 例 PD=0 且死亡。PFS 很可能以月记录且对应 ICI 治疗期，缺少足以确认的字段说明。原发灶主候选 50 人中有 14 个 PD 和 11 例死亡。82 张可配对切片中仅 58 张时点严格写为 Non-treated。不能直接以 59 人或 90 人作为未治疗原发灶样本量。主检验拟用患者连续结构分数与经确认的 PFS，次要为 OS 和最佳疗效，单臂无法推断治疗获益。

### BRAF

- `braf_clean.tsv` 逐片在 S1 的第 2 或 3 列找到对应名称，原发 153 片 / 151 人、转移 81 片 / 68 人。第 40 列为一线方案，常见 FOLFOXIRI + 贝伐珠单抗 36 人、FOLFIRI + 贝伐珠单抗 23 人、FOLFOX + 贝伐珠单抗 18 人。第 45、46 列为一线 PD 和 PFS，第 66 列为生存状态，第 68、69 列分别从诊断转移病或开始一线治疗计 OS。疑似月，不换算。一线 PD 不是抗 BRAF 或免疫线 PD。
- 141 例一线可配对，117 例进展、104 例死亡，1 例 PD=0 且死亡。另按一线 OS 单独有 142 人、105 例死亡。199 片中 167 片严格为 Non-treated。原发表对 MSS 的描述与 S1 第 85 列不完全相容。165 人中 pMMR 112、dMMR 48、缺失 5，141 人中为 102 和 39，不自动删除异质病例，必须核查作者最终样本 ID。

### VALENTINO

- `valentino_clean.tsv` 保留 ID 的前导零。只有 2 张末尾 P 和 2 张末尾 M，174 张无切片部位标志。第 5 列只描述原发肿瘤解剖位置。第 2 列随机 A 组 92、B 组 84。按 [VALENTINO 研究方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC8379288/) 均以 FOLFOX-4 联合帕尼单抗诱导，A 组以 5-FU / 亚叶酸联合帕尼单抗维持，B 组以帕尼单抗维持；第 42 列实际接受维持的 Y 有 126 例。第 14 列为 MSS 134、MSI 5、未知 37。按随机分组与实际维持分开处理。
- 试验 PFS 从随机化至进展或任意原因死亡，OS 至任意原因死亡，无事件者按末次已知存活日删失。S1 第 46–49 列为 PD、PFS、Death、OS，疑似天。试验定义明确，但不能证明 S1 的单一 PD 标志已包括死亡。`0001-027` 为 PD=0、PFS=0、死亡=1、OS=418，排除零时长。`0001-019` 为 PFS=112、PD 与死亡缺失。174 个正时长配对中 PD 156，死亡 111。原发灶候选为 0 反映标注不足。
- 补充方法记录三队列原始扫描均用 AxioScan.Z1。发布层为 MISSONI/BRAF 的 349 个 0.11 µm/px CZI 和 VALENTINO 的 178 个重采样、锐化后 0.44 µm/px TIFF。队列差异与分辨率重合。不可将其视为独立医院效应或纯分辨率效应。

## TCGA-COAD 和 READ

复用 `02_data/tcga_inventory.csv`，以患者条码的 6–7 位提取 TSS，按 [GDC TSS 表](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tissue-source-site-codes) 将同名来源合并。624 张诊断片对应 616 人，37 个 TSS、24 个来源。见 `tcga_sites.tsv` 和 `tcga_coadread_splits.tsv`。按来源人数递减，兼顾 COAD / READ 负载分为 253、91、88、95、89 人，0 折为外部留出，1 折为验证，2–4 折为开发。AA 173 人和 AG 80 人同属 Indivumed，一并留出，主外推只有一个来源。患者哈希折仅供敏感性比较。同一患者、TSS 或同名来源都不跨主折。来源不能保证是扫描医院或扫描批次。TCGA RNA 共 624 人，临床分期完整的 OS 主模型 578 人，和 624 张 WSI 属于不同分母。基于已有 PanCan CDR / GDC 整理表的 OS 以天为单位，死亡=1。MSI 取自分子亚型，其余编码为其他，不据此推断 IHC pMMR。保留 CMS 完整病例与缺失信息。

## CPTAC-COAD

[TCIA 集合](https://www.cancerimagingarchive.net/collection/cptac-coad/) 标称 106 人 / 373 张 SVS。[PathDB 文件级快照](https://pathdb.cancerimagingarchive.net/system/files/collectionmetadata/202401/cohort_builder_v1_01-16-2024.csv) 按 collection 精确匹配得到 178 个不同 ID / 369 个唯一 URL。Aspera 返回前端页面，另查 GDC CPTAC-2/3 Slide Image 未得到本批清单，无法逐项解释版本差异。禁止用补行、截断或自动推测把两组数对齐。
- `cptac_coad_matched.tsv` 以 PathDB patient_id 与本地 2019 release 的 PATIENT_ID 精确连接，SAMPLE_ID 再对应实际矩阵列。`cptac_patient.tsv` 汇总到病例。97 个蛋白组 ID 全部命中，共 209 片。组学对照表的取材为冷冻恶性组织，不能证明所连切片均为相同肿瘤或取样块。已证实切片组织配对 0，需切片级组织来源表或病理复核，保留未匹配影像 ID。
- 组学内部 106 例 RNA、97 例蛋白、96 对重叠。生存字段为 OS_MONTHS 和 OS_STATUS、DFS_MONTHS 和 DFS_STATUS，按冒号前编码读取，无法核实时点时仅引用源终点。OS 死亡 8 例，暂不拟合多变量 Cox。该蛋白验证与病理图像外推分别报告。

## 空间队列和其余临床结局

| 来源 | 时间、事件和分析限制 |
|---|---|
| CODEX | 作者同系分析代码将 OS_Censor / DFS_Censor 放在 Surv 的 status 位。按 1=事件探索，原始时长不换算，时间原点与单位需再核。35 例有 17 个 OS 和 11 个 DFS 事件，覆盖率可估的 33 人中分别为 15 和 10。 |
| Stage III IMC | `Reccurrance` 中 recur 38、no recur 11、未知 3。`5YearSurvival` 小于 5 年 32、大于 5 年 20。`DaysSurvival` 缺少可靠的逐人死亡指示，不反推 OS，不把二分类 OR 写成 HR。 |
| Orion | 作者 `OSDays` 与 `PFSDays` 以天记录。按 1 减相应 Censor 作候选事件，各有 16 和 25 例。OS 与 Death 有 1 例差异，PFS 与 Recurrence 有 2 例差异。原研究将根治意图切除后复发和可测量疾病进展合并，PFS 与复发并非同义。完整细胞表仅 4 人，均不做确证性生存检验。 |
| GSE39582 | 原发结直肠癌，os.delay (months) 与 os.event，RFS 按 rfs.delay 和 rfs.event，未单独确认 RFS 的时间单位。 |
| GSE17538、GSE17536 | overall survival follow-up time 和 overall_event，dfs_time 和 dfs_event。按源值，单位疑为月，不能据此给出绝对生存率。后者完全嵌套在前者，不能算作独立复现。 |
| GSE179351 | CRC 取 GEO 与补充表 S9 同时支持的病例。Pre-Tx、Pre-xRT、Post-xRT 各自描述 CR/PR 对 SD/PD。 S10 的 PDAC 和不明确映射不进入 CRC 估计。 |
| GSE205506 | 新辅助抗 PD-1 的 pCR 按患者。肿瘤治疗前、治疗后、术后正常分开。 |
| IMvigor210 | 尿路上皮癌。源对象 OS 以月计，治疗反应 CR/PR 对 SD/PD。excluded 与 inflamed 比较不包含 desert。重复患者核对临床字段一致后合并。 |

原始队列源证据与读取范围见 `methods_and_sources.md`。当前无任何真实 H&E 预测进入临床检验。
