# NicheGate · Windows 上机手册

目标为 Windows x64、GeForce RTX 5070 Ti 16 GB、64 GB 内存。**当前只允许 Orion 技术试验。** Phase 1 的 Gate 1 未通过。配准、病理掩膜、真实模型和临床外推均未验收。请分节运行，保留所有人工复核点。以下命令可在同一个 PowerShell 窗口依次执行，不需要管理员终端。

## 1　复制一次，建立独立环境

把交接包 `NicheGate_win_cu128.zip` 放到 `I:\NicheGate`。新目录首次解压，已有目录时请保留已有工作区，切勿覆盖人工核准的清单。也可直接复制整个 `05_gpu_pipeline` 文件夹。包内含脚本、5 个外部队列、Orion 的清单和模板，不含原图、权重、个人凭据或模型。

```powershell
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath 'I:\NicheGate'
if (-not (Test-Path '.\05_gpu_pipeline')) {
    Expand-Archive -LiteralPath '.\NicheGate_win_cu128.zip' -DestinationPath .
}
Set-Location -LiteralPath '.\05_gpu_pipeline'
$env:OMP_NUM_THREADS = '4'
$env:PYTHONUTF8 = '1'
$env:PYTEST_DISABLE_PLUGIN_AUTOLOAD = '1'
$env:HF_HOME = Join-Path $PWD 'work\hf'
$env:TORCH_HOME = Join-Path $PWD 'work\torch'
New-Item -ItemType Directory -Force -Path '.\work' | Out-Null
nvidia-smi
if ($LASTEXITCODE -ne 0) { throw 'Check NVIDIA driver first' }
if (-not (Test-Path '.\.venv\Scripts\python.exe')) {
    if (Test-Path 'H:\python312\python.exe') {
        & 'H:\python312\python.exe' -m venv .venv
    } else {
        py -3.11 -m venv .venv
    }
    if ($LASTEXITCODE -ne 0) { throw 'Python 3.11/3.12 x64 required' }
}
$Py = (Resolve-Path '.\.venv\Scripts\python.exe').Path
function Invoke-NichePython {
    & $Py @args
    if ($LASTEXITCODE -ne 0) { throw "NicheGate stopped with exit code $LASTEXITCODE" }
}
Invoke-NichePython -c "import sys,struct; assert sys.version_info[:2] in [(3,11),(3,12)] and struct.calcsize('P')==8; print(sys.version)"
Invoke-NichePython -m pip install --upgrade pip
Invoke-NichePython -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 'torch==2.8.0+cu128' 'torchvision==0.23.0+cu128'
Invoke-NichePython -m pip install '--only-binary=:all:' -r .\requirements_win_cu128.txt
Invoke-NichePython -m pip check
Invoke-NichePython -m pip freeze | Set-Content -Encoding UTF8 .\work\packages.txt
nvidia-smi | Set-Content -Encoding UTF8 .\work\nvidia-smi.txt
```

首选上述独立 venv。若 PC 只有 Conda，可在本目录改用 `conda env create -f .\environment_gpu.yml`、`conda activate nichegate`，令 `$Py = (Get-Command python).Source` 后定义同一函数，再安装完整锁文件和执行检查。YAML 固定 Python 3.11 和直接依赖，完整锁文件在 Windows x64 解析为 Python 3.11 的 65 个包或 Python 3.12 的 66 个包。重开终端时恢复工作目录、环境变量、`$Py` 与函数即可。

- [NVIDIA 计算能力表](https://developer.nvidia.com/cuda/gpus) 将 RTX 5070 Ti 列在 12.0。`sm_120` 是目标架构。[PyTorch 2.7](https://pytorch.org/blog/pytorch-2-7/) 开始支持 Blackwell，项目使用[官方 2.8.0 和 torchvision 0.23.0 的 cu128 配对](https://pytorch.org/get-started/previous-versions/)。以 PyTorch 实际加载的 CUDA 版本、架构和计算测试为准。不要把 nvidia-smi 的显示版本当作 Python 轮子版本。
- [OpenSlide Python](https://openslide.org/api/python/) 和 openslide-bin 一起安装，避免人工复制 DLL。单场景 BGR24 CZI 走 pylibCZIrw，TIFF 优先走 OpenSlide，不能识别时用 tifffile、imagecodecs 和 Zarr 2 按区域读。只接受已核对的 RGB、方形像素和物理标尺。多场景、灰度、不同平面或其他颜色编码需要复核。

## 2　离线验收与下载预览

```powershell
Invoke-NichePython .\run_pipeline.py smoke
Invoke-NichePython .\run_pipeline.py smoke-gpu --num-workers 4
Get-Content -Raw .\work\smoke_gpu.json
Invoke-NichePython .\run_pipeline.py audit
if (-not (Test-Path '.\reviewed_manifests')) {
    Copy-Item -LiteralPath '.\manifests' -Destination '.\reviewed_manifests' -Recurse
}
Invoke-NichePython .\run_pipeline.py prepare --cohort Orion --manifests reviewed_manifests --limit 1
```

`smoke` 跑合成 CPU 测试。Mac 的通过记录不代表 PC 验机。只有 `smoke-gpu` 正常退出、当次 JSON 的 `io_status` 和 `gpu_status` 均为 `PASS`，才接受本机技术冒烟。该命令逐项检查 Windows、5070 Ti、能力 12.0、sm_120、cu128 版本、原生 BF16、三种合成文件读片、spawn、随机初始化 ResNet-50 双尺度前向和一次图模型反向更新。预期特征为 8 × 2 × 2048。该测试不下载权重，不证明真实基础模型或 128 批次能在 16 GB 下跑满。若失败，保留 JSON 和错误输出，修复后再往下走。

## 3　先取一对 Orion 文件，验证真实编码器

首对 CRC01 的 H&E 为 1,029,045,332 字节，细胞 CSV 为 813,143,745 字节。以下 `--execute` 才会下载。若已有原文件，按清单原名放进 `work\raw\Orion` 或 `work\raw\Orion_cells`。可从 Mac 的 `02_data/spatial_protein/orion` 拷贝 CRC12、25、30、33_01 四份完整 CSV 的文件内容，需解析软链。抽样条带不能用于训练。预览或复跑时保留原始 `manifests`，只编辑副本。

```powershell
Invoke-NichePython .\run_pipeline.py prepare --cohort Orion --manifests reviewed_manifests --limit 1 --execute
Invoke-NichePython .\run_pipeline.py extract --cohort Orion --manifests reviewed_manifests --limit 1 --encoder phikon-v2 --device cuda --amp bf16 --batch 128 --num-workers 4 --slide-cache-mb 256
Invoke-NichePython -c "import numpy as np; z=np.load('work/cache/phikon-v2/Orion/CRC01.npz'); x=z['features']; print(x.shape,z['mpp'],z['amp'],z['batch_limit']); assert x.ndim==3 and x.shape[:2]==(len(z['xy']),2) and len(x)>0 and np.isfinite(x).all() and str(z['amp'])=='bf16'"
```

1. 预览和下载会核对 Orion 影像与细胞表的患者、切片。每个文件使用 .part 断点续传，核对字节、已有 SHA-256 及可用的分段 ETag，拒绝 HTML。首份没有上游 SHA-256 的文件只建立本地摘要，仍须核实来源。下载凭证在 `work/raw/<队列>/verified.tsv`。断点后复用同一命令。短清单测试不会清空已有回执。
2. H&E 初始 mpp 来自 mIF。OpenSlide 报告值与声明偏差超过 8% 或两轴差超过 2% 时停止。无元数据时必须先核对真实标尺。局部 200 µm 与上下文 800 µm 均缩放至 400 px，再按编码器处理。局部、上下文分两次前向，单次上限为 128 张 RGB。默认 CUDA `torch.bfloat16` AMP，缓存为 FP16，逐片保存坐标、编码器、源摘要、mpp、AMP 和最终批量上限。遇到 CUDA OOM 自动将失败批次减半，原位重试，后续沿用较小上限。单张也失败则停止。更换精度、标尺、权重、预处理或训练参数时更换工作根目录，保留已验证的 raw。
3. [PyTorch DataLoader](https://docs.pytorch.org/docs/2.8/data.html) 默认 4 个 spawn 进程，按序预取，每进程 2 批、每批最多 16 对。每个读片进程独立打开文件，OpenSlide 或 Zarr 的缓存上限默认 256 MiB，4 个读进程合计约 1 GiB，另有预取和进程占用。整片不载入显存。若排查读取问题可加 `--num-workers 0`。模型加载 OOM 或读片报错不会被降批机制掩盖。
4. 默认 [Phikon-v2](https://huggingface.co/owkin/phikon-v2) 的 CLS。另可对同一首片将编码器改为 `resnet50` 或 `uni2-h`，同样从 128 开始。[UNI2-h](https://huggingface.co/MahmoodLab/UNI2-h) 和可选的 [Virchow2](https://huggingface.co/paige-ai/Virchow2) 需相应账户许可及本地登录。固定预处理、模型版本和权重哈希后再扩量。Phikon-v2 可能与 TCGA、CPTAC 存在预训练重叠，外推报告需披露。

## 4　扩至 Orion 并检查配准

确认首片方向、颜色、mpp 和缓存后再执行。41 对文件对应 40 人，CRC33 两张片归同一人。标称 H&E 39.725 GB 加 CSV 32.817 GB，合计 72.542 GB，另需给下载临时文件、模型和缓存留空间。

```powershell
Invoke-NichePython .\run_pipeline.py prepare --cohort Orion --manifests reviewed_manifests
Invoke-NichePython .\run_pipeline.py prepare --cohort Orion --manifests reviewed_manifests --execute
Invoke-NichePython .\run_pipeline.py extract --cohort Orion --manifests reviewed_manifests --device cuda --encoder phikon-v2 --batch 128 --num-workers 4 --amp bf16
if (-not (Test-Path '.\registration.tsv')) {
    Copy-Item -LiteralPath '.\reviewed_manifests\registration_template.tsv' -Destination '.\registration.tsv'
}
```

**在此停下人工复核。** 逐片确认方向、原点、组织边缘、裁切和尺度，用至少 3 个非共线标志确定变换，在独立标志上记录残差和病理审核。两行 `a b c`、`d e f` 把 mIF 物理微米坐标映射到 H&E 物理微米。模板中的单位阵与 verified=0 是占位。只有实际核准后才能把对应行设为 1。若排除切片，Orion 两份副本同步保留合格的同一组 patient、slide。当前候选界面以表型密度估算，尚未整合病理复核的肿瘤、肌层和血管掩膜，只作工程试验。

## 5　配准通过后训练 Orion，保留两种负对照

```powershell
Invoke-NichePython .\run_pipeline.py fit --cohort Orion --manifests reviewed_manifests --registration registration.tsv --device cuda --encoder phikon-v2 --amp bf16 --batch 128 --num-workers 4 --epochs 15
Get-Content -Raw .\work\models\phikon-v2\gate2.json
```

`fit` 检查成对下载回执、配准和按片标签，复用合格特征。丰度、界面概率、界面覆盖率三项监督均排除 CD8 标签。每轮每片最多 4,096 个邻近节点，半径 325 µm，含自己最多 9 个邻居。患者分组五折，真实对应、坐标打乱和患者错配三个模型共享切分。检查各目录 `folds.tsv`、`oof.tsv`、`oof_patient.tsv`、`lock.json` 和权重摘要。Gate 2 以患者内区域 Spearman 相关等权平均，2,000 次患者重抽样。均值 ≥0.30、95% 下限 >0 且优于两种负对照才满足数值条件。无变异患者不进入相关均值。技术测试无法替代 Gate 1。

可选消融沿用同一切分和训练设置。ABMIL 只看袋级汇总，丰度单头只比较丰度。跨编码器消融需先按上述步骤分别提取并训练。

```powershell
Invoke-NichePython .\03_train_spatial_niche_gnn.py work/reviewed/Orion.tsv work/cache/phikon-v2/Orion work/labels work/ablations/abmil --arch abmil --device cuda
Invoke-NichePython .\03_train_spatial_niche_gnn.py work/reviewed/Orion.tsv work/cache/phikon-v2/Orion work/labels work/ablations/abundance --mode abundance --device cuda
Invoke-NichePython .\03_train_spatial_niche_gnn.py work/reviewed/Orion.tsv work/cache/phikon-v2/Orion work/labels work/ablations/structure --mode structure --device cuda
Invoke-NichePython .\03_train_spatial_niche_gnn.py work/reviewed/Orion.tsv work/cache/phikon-v2/Orion work/labels work/ablations/local --local-only --device cuda
```

## 6　未来多中心评估，当前不执行

Gate 1 失败，**目前禁止正式外推**。只有独立证据使 Gate 1 通过、落实病理掩膜、配准和 Gate 2 审核通过后，才可由审核者依据 `review_template.json` 创建 `review.json`，签认四项条件和对应 `aligned/lock.json` 的 SHA-256。原模板全部保持关闭。以下代码在下载前先核对审查和模型记录。每次选一个队列，先 TCGA，再 CPTAC、BRAF、VALENTINO、MISSONI，逐队列检查容量、元数据和终点。

```powershell
$Cohort = 'TCGA'
$Model = '.\work\models\phikon-v2'
if (-not (Test-Path '.\review.json')) { throw 'Independent scientific review required' }
$Audit = Get-Content -Raw (Join-Path $Model 'gate2.json') | ConvertFrom-Json
$Review = Get-Content -Raw '.\review.json' | ConvertFrom-Json
$Digest = (Get-FileHash -Algorithm SHA256 (Join-Path $Model 'aligned\lock.json')).Hash.ToLowerInvariant()
foreach ($Key in @('gate1_passed','masks_checked','registration_checked','gate2_accepted')) {
    if ($Review.$Key -isnot [bool] -or $Review.$Key -ne $true) { throw "Review missing $Key" }
}
if (-not $Audit.meets_numeric_criteria -or $Audit.folds -ne 5 -or $Audit.model_sha256 -ne $Digest -or $Review.model_sha256 -ne $Digest) {
    throw 'Gate 2 or model digest mismatch'
}
Invoke-NichePython .\run_pipeline.py prepare --cohort $Cohort --manifests reviewed_manifests
Invoke-NichePython .\run_pipeline.py prepare --cohort $Cohort --manifests reviewed_manifests --limit 1 --execute
```

先检查首张的组织、分辨率、读片和完整性。TCGA 361.84 GB，BRAF 770.36 GB，VALENTINO 220.42 GB，MISSONI 448.57 GB。CPTAC 大小未知，PathDB 逐文件清单与 TCIA 门户汇总不同，逐一核对访问和来源。BRAF 的 12 条文件字节冲突也需复核。再在同一终端对当前已审核队列执行下列两行。

```powershell
Invoke-NichePython .\run_pipeline.py prepare --cohort $Cohort --manifests reviewed_manifests --execute
Invoke-NichePython .\run_pipeline.py external --cohort $Cohort --manifests reviewed_manifests --review review.json --device cuda --encoder phikon-v2 --batch 128 --num-workers 4 --amp bf16
```

`external` 重新校验三套模型与切分、四项审核和锁文件摘要，通过后提取、推断和评估。患者分数先按预测界面概率加权汇总片内区域，再等权平均合格切片。输出在 `work/inference/phikon-v2/<队列>`，包括 PNG、区域 NPZ、slides.tsv、patients.tsv、clinical_audit.tsv、evaluation.tsv、inference.json。模型间方差和条件方差尚未校准。来源探针为患者级三折平衡准确率和随机基准，无法排除所有染色混杂。

- TCGA 预定仅在来源保留折 0 验证 OS。无图像排除时，253 人中有 228 例 OS 可用，227 例协变量齐全。只有一个保留来源。CPTAC 仅在确认肿瘤组织匹配后才能检验蛋白相关。
- CPTAC 和三个 EBI 队列的 `clinical_release` 在切片和患者两级均为 0，只有核准的对应行可在副本启用。MISSONI 还限定治疗人群和原发候选。BRAF、VALENTINO 分开评估。单中心治疗关联无法推断个体治疗获益。
- PFS 单位、起点、死亡及删失规则未齐，不能直接把 progression_only 填入 event。正式分析前在临床副本填入经证实的 time 和 0/1 event。少于 10 个事件不拟合自动单变量 Cox，不把零可用人数写成零事件。
