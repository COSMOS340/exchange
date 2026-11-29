@echo off
setlocal
cd /d "%~dp0"

echo HCAR2 step 64 - four systems, 5 ns each, CUDA
if exist "output" goto existing_output

where conda >nul 2>&1
if errorlevel 1 (
  echo ERROR: conda was not found. Open Anaconda Prompt and run this file there.
  exit /b 1
)

call conda create -y -n hcar2-md -c conda-forge python=3.11 openmm openmmforcefields pdbfixer mdanalysis rdkit openff-toolkit matplotlib numpy
if errorlevel 1 (
  echo Existing environment or create failed; checking it with conda install...
  call conda install -y -n hcar2-md -c conda-forge python=3.11 openmm openmmforcefields pdbfixer mdanalysis rdkit openff-toolkit matplotlib numpy
  if errorlevel 1 exit /b 1
)
call conda activate hcar2-md
if errorlevel 1 exit /b 1
python -c "import openmm as mm; import openmmforcefields, pdbfixer, MDAnalysis, rdkit, openff.toolkit, matplotlib, numpy; names=[mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]; print('OpenMM platforms:',names); assert 'CUDA' in names, 'CUDA platform unavailable'"
if errorlevel 1 exit /b 1

python run_md.py --system all --ns 5 --platform CUDA
if errorlevel 1 (
  echo ERROR: run stopped. Preserve the entire output directory before investigating.
  exit /b 1
)
echo COMPLETE: inspect the log and figures under output.
exit /b 0

:existing_output
echo Existing MD output found. Nothing was overwritten.
echo Preserve the entire output directory. To recalculate completed trajectories, see README.md.
exit /b 2
