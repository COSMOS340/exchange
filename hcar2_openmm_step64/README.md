# HCAR2 OpenMM GPU handoff (step 64)

This folder contains the step 63 HCAR2 receptor and the **first** docked pose of niacin, DMF, and MMF, converted from Vina PDBQT to bond-aware SDF with Meeko. `run_md.py` uses relative paths, so keep `input/` beside the script. Do not commit `output/` trajectories back to GitHub.

## PC setup

Use a Windows Conda Prompt on the PC. Install a current NVIDIA driver first and verify `nvidia-smi`. The exact CUDA platform availability must be checked on that machine.

```bat
git clone https://github.com/COSMOS340/exchange.git
conda create -y -n hcar2-md -c conda-forge python=3.12 openmm openmmforcefields pdbfixer mdanalysis rdkit openff-toolkit ambertools matplotlib numpy
conda activate hcar2-md
python -c "import openmm as mm; print([(mm.Platform.getPlatform(i).getName()) for i in range(mm.Platform.getNumPlatforms())])"
cd /d PATH_TO_CLONED_REPO\hcar2_openmm_step64
python run_md.py --system apo --ns 0.02 --platform CUDA
python run_md.py --system all --ns 5 --platform CUDA
```

Replace `PATH_TO_CLONED_REPO` with the actual directory where your brother clones `COSMOS340/exchange`. `--system all` runs apo, niacin, DMF, MMF in that order; the 0.02 ns apo run is a software and CUDA smoke check. Run the production command only after checking its PDB, log, and trajectory. `--ns 5` means 5 ns **per system**. Run `python run_md.py --help` for options.

## Outputs and interpretation

`output/03_对象/` contains DCD, minimized/final PDB, and numeric NPZ. `output/02_表格/` contains CA RMSD, protein Rg, residue RMSF summaries and ligand contact occupancy (<3.5 Å). `output/01_图形/` contains PNG/PDF plots; `output/04_日志和检查/md_run.log` tracks progress. A 5 ns run at 2 fs is 2.5 million steps per system, with a frame every 10 ps. Inspect all figures for clipping, axes, and outliers before using them.

This is GBn2 implicit solvent with NoCutoff, no membrane and no Gi. HCAR2 is a membrane GPCR, so these trajectories cannot establish physiological binding stability, agonism, or the ranking of ligands. Runtime on this PC has not been measured; avoid treating the estimate from the Mac as a GPU benchmark. Atom protonation and GAFF parameterization need inspection, especially for acidic ligands. The script computes heavy-atom proximity to specified residue numbers, not hydrogen-bond occupancy or MM-GBSA.

## Input provenance

- `input/receptor_HCAR2.pdb`: step 63, `63.HCAR2老药新用与分子对接/输入/receptor_HCAR2.pdb`, extracted HCAR2 chain R from 8IY9.
- `input/{niacin,DMF,MMF}_pose.sdf`: first conformer from step 63 `输出/03_对象/*_vina_out.pdbqt`, converted with `meeko.PDBQTMolecule` and `RDKitMolCreate`; original bond order and Vina pose coordinates retained.
