# 分析方法、图注和阅读范围

## 临床转化路径

参考 [npj Digital Medicine 2025 标杆的研究框架](https://doi.org/10.1038/s41746-025-02179-9)，本项目先检验界面结构是否提供超出细胞数量的信息，再定位细胞来源和机制候选，分别评估患者结局与治疗反应，最后考虑能否在常规 H&E 中跨来源迁移。当前只复用转化问题的组织方式。三个空间平台各自分析，不把不同抗体或注释强制映射成同一种分子亚群。全项目以患者为独立分析单位。标杆、平台论文与 NicheNet 的 PubMed 标识及书目元数据存于 `02_data/sources/pmid_index.json`。

## 图 1　界面覆盖率和 CD8 相对进入

[A] 每增加 10 个百分点共同覆盖率，内外 CD8 密度比的自然对数改变多少。绿色圆点为主模型，蓝色方块为事后增加几何变量和期望覆盖率后的剩余部分。线段是患者聚类的 95% 区间。[B] 每个小提琴对应保持巢外两类细胞数及其合并坐标的 199 次标记交换，横线为 2.5%–97.5% 分位数。红色菱形为实测回归系数。置换分布的中心可以偏离 0。[C] 分母为该模型患者数及平台实际纳入的患者数，无伪计数的计数模型另有有效分母。`gate1.tsv`、`geometry_sensitivity.tsv` 和各平台 `*_null.tsv` 为绘图数据。

| 平台与核查范围 | 实际可测口径 |
|---|---|
| [Schürch 等](https://pubmed.ncbi.nlm.nih.gov/32763154/) 的 [Mendeley v1](https://data.mendeley.com/datasets/mpjzbtfgfr/1) | 读完整 CSV、作者分群、坐标及患者 ID。去掉 dirt，保留其余细胞作分母。tumor cells、stroma、含 macrophages 的类、CD8+ T cells、vasculature 或 lymphatics。平滑肌类别不进 stroma。按 0.377 µm/px 转换，依据 [同源数据的后续分析](https://www.nature.com/articles/s42003-026-09984-2_reference.pdf#page=12)，尚无原始逐 ROI MPP。另核对 [原始分析代码库](https://github.com/nolanlab/NeighborhoodCoordination) 中的生存程序及 [验证表](https://github.com/BiomedicalMachineLearning/CRC_Spatial_Landscape/tree/main/Data/CODEX_validation)。 |
| [Stage III CRC IMC](https://pubmed.ncbi.nlm.nih.gov/40189697/) | 读 [Zenodo 13901180](https://zenodo.org/records/13901180) 的细胞表，限 Cancer。取 Tumor 各类、Stromal、Macrophages 和 CD8 T cell。按坐标单位 1 µm 工作。读 [作者临床表](https://github.com/BiomedicalMachineLearning/CRC_Spatial_Landscape/blob/main/Data/samples.csv)。公开表缺乏可单独排除血管周肌细胞所需的内皮标签，严格验证不合格。 |
| [Orion](https://pubmed.ncbi.nlm.nih.gov/37349501/) | 读正文生存方法、Fig. 4 相关界面说明、[作者 MATLAB 汇总表](https://github.com/labsyspharm/orion-crc/blob/main/matlab-sumAllsample-20220710.mat) 和本地 OME 标尺。完整表为 CRC12、25、30、33_01，按 mIF 0.325 µm/px。各通道在 log1p 缩尾后按片 Otsu 分门。Pan-CK⁺ CD45⁻ 作为上皮，CD31⁺ 非免疫且非上皮作为血管代理，SMA⁺ 非免疫、非上皮且非血管作为基质，CD45⁺ CD3e⁻ 且 CD68 或 CD163 阳性作为髓系，CD45⁺ CD3e⁺ CD8a⁺ 作为 T 细胞。这里不测 DAB2，无法单凭 SMA 区分所有肌层。 |

在坐标可用时，删除距血管代理 20 µm 内的基质细胞。所有平台另剔除 30 µm 高斯平滑后基质占比至少 70% 的肌束样区中的基质细胞。该启发式也可能去掉真实高密度 CAF，不能保证清除全部正常肌层。保留原细胞总数作分母。过滤前后见 `filter_qc.tsv`。Orion 和 CODEX 分别剔除 101,922 和 6,327 个血管邻近基质代理。三平台尚无统一病理划定的恶性边界。

1. 10 µm 栅格，平滑 σ=16.5 µm，总细胞平滑密度至少 0.10，肿瘤或上皮比例 ≥50%，闭运算一轮。四连通域 ≥3,500 µm²，内外层各有 ≥2,000 µm²，合并至少 30 个细胞。边界每 10 µm 取点，离空白 ≥20 µm，合格周长 ≥120 µm。外带每个位置只归属最近的一个癌巢。CD8 不进入掩膜、阈值、选择或任何结构标签。
2. 共同覆盖率的分母是合格边界点，分子是 30 µm 内同时有外带基质及髓系细胞的点。按闭合轮廓计算最大连续覆盖段和未覆盖段，空白会截断连续段。缺口全分布见 `*_gaps.tsv.gz`。邻接为 20 µm 内有基质邻居的外带髓系细胞比例。缺一种时记 0，另有 `MF_pairs_possible`。MST 丰度为上皮、髓系、基质细胞比例的几何均值。患者覆盖率按边界长度加权。
3. 主终点为 `ln[((CD8内+0.5)/内带面积) / ((CD8外+0.5)/外带面积)]`。两带宽度均为 50 µm。组内中心化消去切片或 ROI 固定效应，另调本癌巢两带合并的基质、髓系、CD8 和上皮比例。各巢等权回归，患者聚类稳健方差和 t 区间，固定效应中无结构变异的区域仍可贡献协变量信息。三个主检验用 BH。置换固定合并髓系与基质位置，在各巢内交换两种标签，再以相同协变量求系数，按两侧尾概率较小者加一校正后乘二，上限为 1。该零假设检验的是相同位置池上的类型排列，不能排除位置池本身有组织。
4. 每个可比较 ROI 取覆盖率最高和最低的巢，平局先平均，患者内平均差后作双侧 Wilcoxon。无伪计数模型以 CD8 内外计数作二项响应，加 log 面积比偏置和区域截距，排除双零及无法在同区比较的病例。另计算 20/40 和 40/75 µm 两组敏感性及剩余覆盖率检验，见补充记录。模型标准误对四位 Orion 患者并不可靠。
5. Orion 条带与整片相互重叠。每位患者一个连续数据片段，头来自 CRC25，按列数和细胞编号完整性核对，条带本身的强度分布决定 Otsu 阈值。每人 16 MiB，去掉跨行内容。与空白及截断边缘距离限制后只剩部分人能配对。条带不可替代整片，不作生存分数或额外独立平台。

## 图 2　细胞来源、跨谱系相关和界面定位

[A] 先算每位患者每个作者亚群内 UMI>0 的比例，再取患者中位数，分母至少 10 个该类细胞。热图显示 GSE178341 的代表性肿瘤亚群，完整表记录其他亚群。`state_summary.tsv` 的 F 依次是 FAP、POSTN、ACTA2、COL1A1，M 依次是 SPP1、C1QC、DAB2、CD163，1 表示检测到，0 表示未检测到，点为任意。单细胞掉失影响比例。不同基因的边际阳性率不能当作单个四阳性亚群的频率。

[B] GSE178341 和 GSE132465 同时有足量两谱系的肿瘤患者分别为 42 和 18 人。SPP1 在髓系列、ITGAV 在成纤维列，COL4A2 在成纤维列、ITGB5 在髓系列。图中 Check q 针对全部 253 个发现集候选，和事先指定轴的小检验族 q 不同。两次筛选均是患者间相关，不是配体活性评分。

- [GSE178341](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178341) 读取原 H5、分群表及患者表，按条码对齐。使用作者 Fibro、Macro、TCD8、Epi 和细分群。原始 370,115 细胞，肿瘤 257,251、正常 112,864。HDF5 超大压缩块由 `chunks.py` 按源文件的 shuffle 和 deflate 顺序分段还原，临时文件独立于数据湖。
- [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465) 读取 raw UMI 和作者注释，Myofibroblasts、Stromal 与 SPP1+、Pro-inflammatory 两组分别作为 F、M。M 含较宽泛的髓系群。故用跨谱系表达描述复核，不能断言同一种巨噬细胞状态。
- [GSE225857](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225857) 按患者、取材和注释聚合，CCT/CCL 为原发，LCT/LCL 为肝转移，F01/03/04/05 与含 _Mac_ 的注释归入两谱系。仅在同一患者两部位均达到门槛时配对，Wilcoxon 检验。MMR 比较在 GSE178341 肿瘤内按患者做 Mann–Whitney。每个对比内统一 BH。
- [GSE205506](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205506) 使用现有 40 个样本矩阵和患者反应映射，≥200 个检出基因。用独立的 COL1A2 / DCN / LUM / PDGFRA 和 CD68 / LYZ / C1QA / CSF1R / TYROBP / LST1 / FCER1G 等标记集合，至少两项检出，只保留唯一命中谱系。另以 CD3D/E 和 CD8A/B 共同检出定位 CD8。治疗反应描述用样本全部合格细胞的伪 bulk，按时间层分别标准化。
- [NicheNet](https://pubmed.ncbi.nlm.nih.gov/31819264/) 只用本地 v2 的 4,986 行人类配受体先验表，双向筛查，不执行靶基因活性推断。按患者、部位和谱系汇总 `log1p(10000 × 基因 UMI / 全部 UMI)`。至少 8 位两种谱系均 ≥10 个细胞的患者，至少 3 人两侧检出率均 ≥5%，在所有合格患者中计算 Spearman，按队列及部位对有效检验校正。未检出、样本不足、无变化者不生成检验。追加候选见 `amendment_03.md`。

[C–D] [GSE280318](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280318) 读五张 8 µm 表达矩阵及位置，肿瘤 P1/P2/P5、邻近组织 P3/P5。原始 2,518,890 个 bin，经在组织内、UMI>0 限定保留 2,506,624。候选界面仅使用 EPCAM、KRT8/18/19/20 中面板可用项，经 σ=24 µm 高斯平滑后除以平滑总 UMI，99% 上限缩尾并 Otsu。作者原始区域标注与其去卷积结果不独立，保留交叉表，不用于主分区。图中 P2 的绿色点为以该 bin 为中心 7×7 窗口内同时有作者 singlet CAF/肌成纤维及巨噬细胞标签的位置，窗口半宽 24 µm。按所有对应区域的有效 bin 为分母。CD8A 以每万 UMI 标准化再算内外比，该 HD 面板未检出 CD8B 特征。32 µm 邻近检验仅在对应谱系内以配体转录本阳性 bin 为分母。接收端可跨分区，不要求位于同一带。空间接近不证明直接接触、转运或蛋白结合。
 
[GSE280313](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280313) 覆盖 P2 癌及两份邻近组织，与 HD 共享患者。[GSE285505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285505) 四份肿瘤组织。常规 Visium 由 55 µm 点直径和 scalefactors 换算，取上皮表达较高 40% 为代理，内外各 125 µm。两种分辨率不能直接合并。

## 图 3　患者预后和蛋白一致性

[A] 在每队列基因内 z 标准化，分别均值形成 F 和 M 模块，再等权平均并按 SD 标准化，每模块至少 2 项测量。缺失蛋白使部分患者测量的标记组合不同。GSE39582、GSE17538、GSE17536 使用 GPL570 单符号注释和多探针中位数。TCGA 读取患者代表性原发样本 STAR 的 TPM，使用 log2(1+TPM)。CPTAC 使用本地 cBioPortal 2019 发布矩阵。Cox 报每 SD 效应，完整病例调整年龄、性别，按分期分层，另报可用 MMR 或分子代理与 CMS 模型，PH 为分数的 Schoenfeld 检验。三项独立 CRC OS 主检验用 BH，其余为探索，分期不共享基线风险。以患者中位数分组的粗模型只作敏感性。

[B] CPTAC 为同一 ID 有两层记录的病例，按患者计算 Spearman。缺失 SPP1 蛋白不能用其他抗体补名。单基因检验有自己的有效分母。[C] GSE17538 分中心重算标准化分数。IMvigor210 用原对象 count 换算 log2(1+CPM)，二项模型按每 SD 估计 OR。反应分组和免疫表型分开。GSE179351 以本地提供的表达矩阵和 S9/S10 对照，按时间拆分。读取范围为 GEO 记录对应的本地矩阵、注释和临床字段，未逐篇重读全部机制论文。来源标识见 [GSE39582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582)、[GSE17538](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17538)、[GSE17536](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17536)、[GSE179351](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179351) 和 [CPTAC 2019](https://www.cbioportal.org/study/summary?id=coad_cptac_2019)。本地临床衍生表和所有源矩阵路径在输入清单中列出。

## 图 4　临床纳排和外部设计

A 的分母为患者和对应组织切片。B 展示患者分折，C 给出不同门户与本地蛋白表的交集。所有病理文件均为元数据。具体事件、治疗线、取材和无法核实的字段见 `clinical_endpoint_dictionary.md`。图件无真实 H&E 模型输出，均为开发期研究图。
