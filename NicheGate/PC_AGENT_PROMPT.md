# NicheGate — Windows RTX 5070 Ti 一趟跑完任务指令（给 PC 端 GPT / Codex 代理）

请在这台 Windows 电脑（GeForce RTX 5070 Ti 16 GB Blackwell + 64 GB RAM）上**一次性自主跑完** NicheGate 数字病理 GPU 流程，把轻量结果传回 GitHub 中转仓库 `COSMOS340/exchange`，完成后让用户可以直接删除本地下载的所有数据释放硬盘。

---

## 1. 拉取仓库与阅读规范
- 选一个空闲空间 ≥ 40 GB 的本地磁盘（例如 `D:\exchange` 或 `I:\exchange`，不要放 C 盘），执行：
  ```powershell
  git clone https://github.com/COSMOS340/exchange.git I:\exchange
  ```
  （若目录已存在，执行 `git checkout main; git pull origin main`。）
- 先只读以下三份文件，确认理解流程后再动手：
  - `NicheGate/05_gpu_pipeline/PC_GPU_RUNBOOK.md`
  - `NicheGate/05_gpu_pipeline/RUN_ONE_SHOT_WIN5070TI.ps1`
  - `NicheGate/05_gpu_pipeline/one_shot_pc_runner.py`

---

## 2. 配置环境与 RTX 5070 Ti 实机验机（必须先通过）
- 在 `NicheGate\05_gpu_pipeline\` 下创建独立 Python 3.11 或 3.12 (x64) 虚拟环境 `.venv`。
- 必须安装支持 RTX 5070 Ti（Blackwell `sm_120`）的官方 CUDA 12.8 轮子与全部锁定的二进制依赖：
  ```powershell
  .\.venv\Scripts\python.exe -m pip install --upgrade pip
  .\.venv\Scripts\python.exe -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 "torch==2.8.0+cu128" "torchvision==0.23.0+cu128"
  .\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r .\requirements_win_cu128.txt
  .\.venv\Scripts\python.exe -m pip check
  ```
  （`requirements_win_cu128.txt` 已含 `openslide-python` + `openslide-bin`、`pylibczirw`、`tifffile`、`imagecodecs`，不要手工配置 DLL。）
- 先运行离线 CPU 与 GPU 验机：
  ```powershell
  $env:OMP_NUM_THREADS = '4'
  $env:PYTHONUTF8 = '1'
  $env:PYTEST_DISABLE_PLUGIN_AUTOLOAD = '1'
  .\.venv\Scripts\python.exe .\run_pipeline.py smoke
  .\.venv\Scripts\python.exe .\run_pipeline.py smoke-gpu --num-workers 4
  ```
- 核对 `work\smoke_gpu.json` 中 `io_status` 和 `gpu_status` 均为 `PASS`（验证 `sm_120` 与原生 `BF16` 正常）后再进入正式下载。

---

## 3. 一趟跑完（核心要求：边下边提特征边删原图，绝不囤积大文件）
- 在 `NicheGate\05_gpu_pipeline\` 目录下运行 `one_shot_pc_runner.py`（或直接运行 `RUN_ONE_SHOT_WIN5070TI.ps1`）：
  ```powershell
  $env:HF_HOME = Join-Path $PWD 'work_oneshot\hf'
  $env:TORCH_HOME = Join-Path $PWD 'work_oneshot\torch'
  .\.venv\Scripts\python.exe .\one_shot_pc_runner.py `
    --root .\work_oneshot `
    --encoders phikon-v2 resnet50 `
    --cohorts MISSONI CPTAC TCGA VALENTINO BRAF `
    --device cuda --amp bf16 --batch 128 --num-workers 4 --slide-cache-mb 256 `
    --epochs 15 --folds 5 `
    --handoff-dir ..\pc_results_nichegate
  ```
- **核心执行守则**：
  1. **边算边删原图**：脚本默认每下载 1 张/1 对切片、提完双编码器 FP16 特征并原子落盘后**立即删除原始 WSI 和 CSV**，**严禁**加 `--keep-raw`，保证磁盘峰值可控（~2–4 GB 原图 + 最终仅 ~2–4 GB 压缩特征），绝不囤积 1.5 TB 原始切片。
  2. **一趟完成全链路**：
     - Orion 41 对（40 人全量 Gate 1 + 配准 QC 缩略图 + 无 CD8 泄漏标签 + `phikon-v2` & `resnet50` 特征）；
     - 5 折空间图网络训练（`aligned` / `shuffle` / `mismatch` 负对照 + `abmil` / `abundance` / `structure` / `local` 消融 + `resnet50` 标杆基线）；
     - 五大临床 WSI 队列（`MISSONI` / `CPTAC` / `TCGA` / `VALENTINO` / `BRAF`）流式提特征与多中心临床推理。
  3. **网络与容错**：
     - 若直连 HuggingFace 下载 `owkin/phikon-v2` 超时，可设置 `$env:HF_ENDPOINT = 'https://hf-mirror.com'` 后重跑；
     - 若中途断网或重启，**直接重跑同一命令即可自动断点续传**（已完成 `.npz` 特征与模型会自动跳过）；
     - 单个远端坏文件会自动记入 `work_oneshot\skipped_slides.tsv` 并清理残余 `.part`，不要因个别坏切片中断整体流程；
     - 若遇 CUDA OOM 脚本会自动降批重试；若遇 Windows 多进程读片报错可降为 `--num-workers 2` 或 `0`。
  4. **科研底线**：严禁修改核心科学统计逻辑、严禁伪造结果或绕过校验；如实保留全部阳性、阴性与跳过记录。

---

## 4. 回传轻量结果并提示清理
- 跑完后，脚本会自动把所有轻量结果（模型权重、`gate2.json`、40 人 Orion Gate 1 与 QC 缩略图、五大临床队列预测表与 `SHA256SUMS_pc_run.tsv`，通常 `< 80 MB`，不含原始 WSI 和 GB 级特征缓存）打包到 `NicheGate\pc_results_nichegate\`。
- 推送前先检查 `NicheGate\pc_results_nichegate\` 内**没有大于 50 MB 的单文件、没有原始切片、没有 `.venv`、没有 `work_oneshot\cache`**。
- 在仓库根目录新建分支并推回 GitHub：
  ```powershell
  Set-Location I:\exchange
  git checkout -b nichegate-pc-results
  git add NicheGate/pc_results_nichegate
  git commit -m "Upload NicheGate one-shot PC RTX 5070 Ti results"
  git push -u origin nichegate-pc-results
  ```
  （若该 PC 暂无 `COSMOS340/exchange` 推送权限，把 `NicheGate\pc_results_nichegate` 打包成 zip 告知用户直接发回即可。）
- **完成后汇报要点**：
  1. Orion 41 对与五大临床队列各自成功/跳过切片数；
  2. `phikon-v2` 与 `resnet50` 的 `gate2.json` 数值结果；
  3. `git push` 分支名与 commit SHA（或 zip 路径）；
  4. 确认推送/备份完成后，提示用户**现在可以直接删除整个本地工作目录释放全部硬盘空间**（删前可选顺手把 `work_oneshot\cache` 约 2–4 GB FP16 特征拷走留底）。
