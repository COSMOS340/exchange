<#
.SYNOPSIS
    NicheGate 一趟跑完 Windows RTX 5070 Ti (16 GB Blackwell / cu128 / 64 GB RAM) 全自动脚本
.DESCRIPTION
    特点：
    1) 自动建独立 Python 虚拟环境 + 安装 PyTorch 2.8.0+cu128 + 验机；
    2) 边下边算边删原图（每次只占约 2-4 GB 原始切片空间，绝不囤积 1.5 TB 切片）；
    3) 一次过跑完：Orion 40人全量 Gate 1 + Phikon-v2 & ResNet-50 双编码器训练/消融 + 五大临床 WSI 队列外推；
    4) 支持断点续传：断网/重启后重跑同一命令会自动跳过已完成的切片；
    5) 跑完自动打包轻量结果（通常 < 80 MB）推送回 GitHub exchange 仓库新分支，然后可直接删除整目录释放全部硬盘！
#>

param(
    [string]$WorkDrive = 'I:\exchange',
    [string[]]$Cohorts = @('MISSONI', 'CPTAC', 'TCGA', 'VALENTINO', 'BRAF'),
    [switch]$AutoPushResults
)

$ErrorActionPreference = 'Stop'

# 1. 拉取或更新仓库
if (-not (Test-Path $WorkDrive)) {
    git clone https://github.com/COSMOS340/exchange.git $WorkDrive
} else {
    Set-Location -LiteralPath $WorkDrive
    git checkout main
    git pull origin main
}

$PipeDir = Join-Path $WorkDrive 'NicheGate\05_gpu_pipeline'
Set-Location -LiteralPath $PipeDir

$env:OMP_NUM_THREADS = '4'
$env:PYTHONUTF8 = '1'
$env:PYTEST_DISABLE_PLUGIN_AUTOLOAD = '1'
$env:HF_HOME = Join-Path $PWD 'work_oneshot\hf'
$env:TORCH_HOME = Join-Path $PWD 'work_oneshot\torch'
New-Item -ItemType Directory -Force -Path '.\work_oneshot' | Out-Null

# 2. 检查显卡与独立虚拟环境
nvidia-smi
if ($LASTEXITCODE -ne 0) { throw '未检测到 NVIDIA 驱动，请先确认显卡驱动正常' }

if (-not (Test-Path '.\.venv\Scripts\python.exe')) {
    if (Test-Path 'H:\python312\python.exe') {
        & 'H:\python312\python.exe' -m venv .venv
    } else {
        py -3.11 -m venv .venv
    }
    if ($LASTEXITCODE -ne 0) { throw '需要 Python 3.11 或 3.12 x64' }
}

$Py = (Resolve-Path '.\.venv\Scripts\python.exe').Path
function Invoke-NG {
    & $Py @args
    if ($LASTEXITCODE -ne 0) { throw "命令失败，退出码 $LASTEXITCODE" }
}

# 3. 首次装依赖（已有 torch cu128 则跳过）
& $Py -c "import torch; assert 'cu128' in torch.__version__ and torch.cuda.is_available()" 2>$null
if ($LASTEXITCODE -ne 0) {
    Invoke-NG -m pip install --upgrade pip
    Invoke-NG -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 'torch==2.8.0+cu128' 'torchvision==0.23.0+cu128'
    Invoke-NG -m pip install '--only-binary=:all:' -r .\requirements_win_cu128.txt
    Invoke-NG -m pip check
}

Invoke-NG -m pip freeze | Set-Content -Encoding UTF8 .\work_oneshot\packages.txt
nvidia-smi | Set-Content -Encoding UTF8 .\work_oneshot\nvidia-smi.txt

# 4. 一趟跑完（边下边提特征边删原图 + 训模型/消融 + 多中心外推 + 打包轻量结果）
$HandoffDir = Join-Path $WorkDrive 'NicheGate\pc_results_nichegate'
$RunnerArgs = @(
    '.\one_shot_pc_runner.py',
    '--root', '.\work_oneshot',
    '--encoders', 'phikon-v2', 'resnet50',
    '--cohorts'
) + $Cohorts + @(
    '--device', 'cuda',
    '--amp', 'bf16',
    '--batch', '128',
    '--num-workers', '4',
    '--slide-cache-mb', '256',
    '--epochs', '15',
    '--folds', '5',
    '--handoff-dir', $HandoffDir
)
& $Py @RunnerArgs
if ($LASTEXITCODE -ne 0) { throw "one_shot_pc_runner.py 失败，退出码 $LASTEXITCODE" }

Write-Host "`n[完成] 轻量结果已打包到: $HandoffDir" -ForegroundColor Green
Write-Host "[可选备份] 如果以后想在 Mac 上零重下重训新模型，可把 work_oneshot\cache (~2-4 GB FP16特征) 拷到U盘/网盘。" -ForegroundColor Cyan

# 5. 回传轻量结果到 GitHub exchange 新分支
if ($AutoPushResults) {
    Set-Location -LiteralPath $WorkDrive
    $Branch = "nichegate-pc-results-" + (Get-Date -Format "yyyyMMdd-HHmm")
    git checkout -b $Branch
    git add NicheGate/pc_results_nichegate
    git commit -m "Upload NicheGate one-shot PC RTX 5070 Ti results ($Branch)"
    git push -u origin $Branch
    Write-Host "`n[全部完成] 结果已推送到分支 $Branch！现在可以放心删除整个 $WorkDrive 目录释放全部硬盘！" -ForegroundColor Green
} else {
    Write-Host "`n下一步：确认结果无误后，执行以下 4 行推回 GitHub，即可删除全部本地数据：" -ForegroundColor Yellow
    Write-Host "  cd $WorkDrive"
    Write-Host "  git checkout -b nichegate-pc-results"
    Write-Host "  git add NicheGate/pc_results_nichegate"
    Write-Host "  git commit -m 'Upload NicheGate PC results'; git push -u origin nichegate-pc-results"
}
