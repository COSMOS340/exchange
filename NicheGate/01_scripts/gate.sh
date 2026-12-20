set -e
source 01_scripts/env.sh
python 01_scripts/serial.py python -u 01_scripts/01_spatial_niche_gate1.py Orion
python 01_scripts/serial.py python -u 01_scripts/01b_gate_stats.py CODEX IMC Orion
python 01_scripts/serial.py Rscript --vanilla 01_scripts/01c_followup.R
