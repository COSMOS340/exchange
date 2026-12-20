#!/usr/bin/env bash
# Local data only. The acquisition scripts are deliberately separate.
set -euo pipefail
cd "$(dirname "$0")/.."
source 01_scripts/env.sh
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
run_local() { python 01_scripts/serial.py "$@"; }
step_python() { run_local python -u "01_scripts/$1.py" "${@:2}"; }
step_r() { run_local Rscript --vanilla "01_scripts/$1.R"; }
shasum -a 256 -c 00_docs/protocol_v1_frozen.sha256
step_python 00_registry
step_r prepare
step_python 01_spatial_niche_gate1 CODEX IMC Orion Strip
step_python 01b_gate_stats CODEX IMC Orion
step_python 01b_gate_stats Strip
step_r 01c_followup
step_python 01_spatial_niche_gate1 CODEX:20:40 IMC:20:40 Orion:20:40 CODEX:40:75 IMC:40:75 Orion:40:75
step_python 01b_gate_stats CODEX_20_40 IMC_20_40 Orion_20_40 CODEX_40_75 IMC_40_75 Orion_40_75
step_python 02_scrna 178341 132465 225857 205506 signal
step_python 03_visium
step_python 04_bulk tcga geo cptac cb
step_r 04b_survival
step_python 05_export
step_python 06_qc mif
step_r 06b_center
step_python 07_robustness
step_r 07b_author
step_python 07c_states
step_python 07d_crosscheck
step_python 07e_candidate
step_python 08_figures
run_local python -m pytest -q 05_gpu_pipeline/tests
run_local python 05_gpu_pipeline/run_pipeline.py audit
step_python 09_validate
