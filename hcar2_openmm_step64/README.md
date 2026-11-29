# HCAR2 OpenMM GPU handoff (step 64)

**Residue-numbering fix (2026-11-29):** OpenMM writes the receptor residues as 1–297, while the source PDB uses 8–304. Earlier contact occupancy selected wrong residues, and RMSF was plotted against the renumbered axis. Update the script before starting production. If a run has already started or finished, preserve its entire `output/` directory. Do not overwrite a DCD to fix this analysis issue.

This folder contains the step 63 HCAR2 receptor and the **first** docked pose of niacin, DMF, and MMF, converted from Vina PDBQT to bond-aware SDF with Meeko. `run_md.py` uses relative paths, so keep `input/` beside the script. Do not commit `output/` trajectories back to GitHub.

## PC setup

Use a Windows Conda Prompt on the PC. Install a current NVIDIA driver first and verify `nvidia-smi`. The exact CUDA platform availability must be checked on that machine.

```bat
git clone https://github.com/COSMOS340/exchange.git
conda create -y -n hcar2-md -c conda-forge python=3.11 openmm openmmforcefields pdbfixer mdanalysis rdkit openff-toolkit matplotlib numpy
conda activate hcar2-md
python -c "import openmm as mm; print([(mm.Platform.getPlatform(i).getName()) for i in range(mm.Platform.getNumPlatforms())])"
cd exchange\hcar2_openmm_step64
python run_md.py --system apo --ns 0.02 --platform CUDA
python run_md.py --system all --ns 5 --platform CUDA
```

Run these commands from the same directory so `cd exchange\hcar2_openmm_step64` points to the clone. `--system all` runs apo, niacin, DMF, MMF in that order; the 0.02 ns apo run is a software and CUDA smoke check. Also run a ligand smoke check before production: `python run_md.py --system niacin --ns 0.02 --platform CUDA`. Run the production command only after checking its PDB, log, and trajectory. `--ns 5` means 5 ns **per system**. Run `python run_md.py --help` for options.

## Outputs and interpretation

`output/03_对象/` contains DCD, minimized/final PDB, and numeric NPZ. `output/02_表格/` contains CA RMSD, protein Rg, residue RMSF summaries and ligand contact occupancy (<3.5 Å). `output/01_图形/` contains PNG/PDF plots; `output/04_日志和检查/md_run.log` tracks progress. A 5 ns run at 2 fs is 2.5 million steps per system, with a frame every 10 ps. Inspect all figures for clipping, axes, and outliers before using them.

This is GBn2 implicit solvent with NoCutoff, no membrane and no Gi. HCAR2 is a membrane GPCR, so these trajectories cannot establish physiological binding stability, agonism, or the ranking of ligands. Runtime on this PC has not been measured; avoid treating the estimate from the Mac as a GPU benchmark. Ligand protonation and the OpenFF Sage 2.3.0/MMFF94 charge assignment need scientific inspection, especially for acidic ligands. The earlier GAFF 2.11 script could not create a ligand system without AmberTools; this version deliberately uses the tested OpenFF route. The script computes heavy-atom proximity to specified residue numbers, not hydrogen-bond occupancy or MM-GBSA.

## Input provenance

- `input/receptor_HCAR2.pdb`: step 63, `63.HCAR2老药新用与分子对接/输入/receptor_HCAR2.pdb`, extracted HCAR2 chain R from 8IY9.
- `input/{niacin,DMF,MMF}_pose.sdf`: first conformer from step 63 `输出/03_对象/*_vina_out.pdbqt`, converted with `meeko.PDBQTMolecule` and `RDKitMolCreate`; original bond order and Vina pose coordinates retained.

## Verification status

Local macOS OpenMM 8.5.1, openmmforcefields 0.16.0, OpenFF Toolkit 0.18.0: all four protein/ligand systems constructed on CPU. A two-step integration and trajectory/analysis smoke test completed for apo and niacin with minimization intentionally bypassed; its coordinates and figures are **not scientific results**. Full energy minimization, 5 ns production, and Windows CUDA execution have not yet been verified.

## Reanalyze an existing trajectory without rerunning MD

Keep the entire existing `output/` directory in place and replace only `run_md.py` with this version. After verifying that each system has its matching `*_minimized.pdb`, `*_final.pdb`, and complete `*_md.dcd` from the **same run**, use:

```bat
python run_md.py --system niacin --reanalyze
python run_md.py --system all --reanalyze
```

The first command handles one ligand; the second handles all four if all four trajectories are complete. Reanalysis writes corrected tables, figures, and NPZ to `output/05_残基编号修正/` and leaves the earlier `output/` products untouched. The script checks the minimized/final PDB atom identities and order, DCD atom count, and readability of the last frame. Because DCD itself does not store atom names, confirm from the run record that its PDB and DCD were produced together. It maps source residue IDs to exported topology by sequence position **and verifies every residue name**, then uses the source IDs for contacts and RMSF. The residue numbering issue does not change whole-protein Cα RMSD or Rg. Do not interpret the old contact occupancy table as the stated residue contacts.
