#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Step 64: HCAR2 OpenMM 分子动力学（隐式溶剂 GBn2）。
系统：apo / niacin / DMF / MMF（配体取自步63 对接构象，OpenFF Sage 2.3.0 参数化）。
分析：MDAnalysis 正确对齐后的 Cα RMSD、残基 RMSF、回旋半径 Rg；配体结合残基接触占有率。
说明：隐式溶剂、无膜、无 Gi；此模拟仅用于方法和短程稳定性探索。
"""
import os, sys, time, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import openmm as mm
import openmm.app as app
import openmm.unit as u

from pathlib import Path
BASE = Path(__file__).resolve().parent
REC_PDB = BASE / "input/receptor_HCAR2.pdb"
POSE = {name: BASE / f"input/{name}_pose.sdf" for name in ("niacin", "DMF", "MMF")}
OBJ=str(BASE / "output/03_对象"); LOG=str(BASE / "output/04_日志和检查")
TAB=str(BASE / "output/02_表格"); FIG=str(BASE / "output/01_图形")
for d in (OBJ,LOG,TAB,FIG): os.makedirs(d,exist_ok=True)

def log(*a):
    m=" ".join(str(x) for x in a); print(m,flush=True)
    with open(f"{LOG}/md_run.log","a") as f: f.write(m+"\n")

def build(system, platform_name):
    from pdbfixer import PDBFixer
    fixer=PDBFixer(filename=str(REC_PDB))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    mod=app.Modeller(fixer.topology,fixer.positions)
    ff=app.ForceField("amber14-all.xml","implicit/gbn2.xml")
    kwargs=dict(solventDielectric=78.5,soluteDielectric=1.0,
                constraints=app.HBonds,rigidWater=True)
    if system=="apo":
        system_omm=ff.createSystem(mod.topology,nonbondedMethod=app.NoCutoff,**kwargs)
        has_lig=False
    else:
        from rdkit import Chem
        from openff.toolkit import Molecule
        from openmmforcefields.generators import SystemGenerator
        rdmol=Chem.SDMolSupplier(str(POSE[system]),removeHs=False)[0]
        if rdmol is None: raise ValueError(f"无法读取 {POSE[system]}")
        mol=Molecule.from_rdkit(rdmol,allow_undefined_stereo=True)
        mol.assign_partial_charges(partial_charge_method="mmff94")
        ligand_top=mol.to_topology().to_openmm()
        conf=rdmol.GetConformer()
        ligand_pos=np.array(conf.GetPositions())*u.angstrom
        mod.add(ligand_top,ligand_pos)
        gen=SystemGenerator(forcefields=["amber14-all.xml","implicit/gbn2.xml"],
                            forcefield_kwargs=kwargs,
                            small_molecule_forcefield="openff-2.3.0",molecules=[mol])
        system_omm=gen.create_system(mod.topology)
        has_lig=True
    log(f"[{system}] 原子数={mod.topology.getNumAtoms()} 配体={has_lig} 平台={platform_name}")
    plat=mm.Platform.getPlatformByName(platform_name)
    props={"Threads":"4"} if platform_name=="CPU" else ({"Precision":"mixed"} if platform_name=="CUDA" else {})
    integ=mm.LangevinMiddleIntegrator(300*u.kelvin,1.0/u.picosecond,0.002*u.picoseconds)
    sim=app.Simulation(mod.topology,system_omm,integ,plat,props)
    sim.context.setPositions(mod.positions)
    sim.minimizeEnergy(maxIterations=500)
    with open(f"{OBJ}/{system}_minimized.pdb","w") as f:
        app.PDBFile.writeFile(sim.topology,sim.context.getState(getPositions=True).getPositions(),f)
    return sim, mod, has_lig

def original_residue_ids(trajectory_protein):
    source=list(app.PDBFile(str(REC_PDB)).topology.residues())
    target=list(trajectory_protein.residues)
    if len(source)!=len(target):
        raise ValueError(f"原始/轨迹蛋白残基数不一致: {len(source)} vs {len(target)}")
    mapping={}
    for src,dst in zip(source,target):
        if src.name!=dst.resname or src.id in mapping:
            raise ValueError(f"残基顺序或名称不一致: {src.name}{src.id} vs {dst.resname}{dst.resid}")
        mapping[src.id]=dst
    return mapping

def analyze(system, dcd, top_pdb, has_lig, result_root=None):
    import MDAnalysis as mda
    from MDAnalysis.analysis import rms
    if result_root is None:
        obj,tab,fig_dir=OBJ,TAB,FIG
    else:
        obj=str(result_root / "03_对象"); tab=str(result_root / "02_表格"); fig_dir=str(result_root / "01_图形")
        for folder in (obj,tab,fig_dir): os.makedirs(folder,exist_ok=True)
    uu=mda.Universe(top_pdb,dcd)
    prot=uu.select_atoms("protein")
    ca=uu.select_atoms("protein and name CA")
    original=original_residue_ids(prot)
    original_by_new={res.resid:int(old) for old,res in original.items()}
    ref=mda.Universe(top_pdb)
    R=rms.RMSD(uu,ref,select="protein and name CA").run()
    t_s=R.results.rmsd[:,1]; rmsd_A=R.results.rmsd[:,2]
    from MDAnalysis.analysis import align
    align.AlignTraj(uu,ref,select="protein and name CA",in_memory=True).run()
    rgs=np.array([prot.radius_of_gyration() for _ in uu.trajectory])
    rmsf=rms.RMSF(ca).run().results.rmsf
    resids=np.array([original_by_new[r.resid] for r in ca.residues])
    out=f"{obj}/{system}_md_data.npz"
    np.savez(out,time_ps=t_s,rmsd_A=rmsd_A,rg_A=rgs,
             rmsf_A=rmsf,resids=resids)
    # 图
    fig,ax=plt.subplots(1,3,figsize=(14,3.6))
    ax[0].plot(t_s/1000,rmsd_A,lw=1.3); ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel("CA RMSD (Å)"); ax[0].set_title(f"{system} CA-RMSD")
    ax[1].plot(t_s/1000,rgs,lw=1.3,color="#2E86C1"); ax[1].set_xlabel("time (ns)"); ax[1].set_ylabel("Rg (Å)"); ax[1].set_title(f"{system} Rg")
    ax[2].plot(resids,rmsf,lw=1.0,color="#117864"); ax[2].set_xlabel("residue"); ax[2].set_ylabel("RMSF (Å)"); ax[2].set_title(f"{system} RMSF")
    plt.tight_layout()
    for e in ("png","pdf"): plt.savefig(f"{fig_dir}/{system}_md_analysis.{e}",dpi=300)
    plt.close()
    # 配体接触占有率
    occ_rows=[]
    if has_lig:
        lig=uu.select_atoms("not protein and not resname HOH and not element H")
        from MDAnalysis.lib.distances import distance_array
        # 关键残基
        key={}
        for res in ["ARG111","TYR87","SER179","PHE180","TYR284","LEU280","PHE277"]:
            name=res[:3]; old_id=res[3:]
            target=original.get(old_id)
            if target is None or target.resname!=name:
                raise ValueError(f"受体中找不到原始残基 {res}")
            key[res]=target.atoms.select_atoms("not element H")
        nfr=len(uu.trajectory); cnt={k:0 for k in key}
        for ts in uu.trajectory:
            for k,ag in key.items():
                if len(ag)==0 or len(lig)==0: continue
                d=distance_array(lig.positions,ag.positions).min()
                if d<3.5: cnt[k]+=1
        for k in key:
            occ_rows.append((k,cnt[k]/nfr*100))
    # 表
    with open(f"{tab}/{system}_md_summary.tsv","w") as f:
        f.write("system\tmean_CA_RMSD_A\tfinal_CA_RMSD_A\tmean_Rg_A\tmean_RMSF_A\n")
        f.write(f"{system}\t{rmsd_A.mean():.3f}\t{rmsd_A[-1]:.3f}\t{rgs.mean():.3f}\t{rmsf.mean():.3f}\n")
    if occ_rows:
        with open(f"{tab}/{system}_ligand_contact_occupancy.tsv","w") as f:
            f.write("residue\tcontact_occupancy_pct(<3.5A)\n")
            for k,v in occ_rows: f.write(f"{k}\t{v:.1f}\n")
    message=f"[分析] {system}: 平均CA-RMSD={rmsd_A.mean():.2f}Å 末帧={rmsd_A[-1]:.2f}Å 平均Rg={rgs.mean():.2f}Å"
    log(message) if result_root is None else print(message,flush=True)

def reanalyze(system):
    import MDAnalysis as mda
    top=f"{OBJ}/{system}_minimized.pdb"
    final=f"{OBJ}/{system}_final.pdb"
    dcd=f"{OBJ}/{system}_md.dcd"
    for path in (top,final,dcd):
        if not os.path.isfile(path): raise FileNotFoundError(path)
    first=app.PDBFile(top).topology
    last=app.PDBFile(final).topology
    def signature(topology):
        return [(a.name,a.element.symbol,a.residue.name,a.residue.id) for a in topology.atoms()]
    if signature(first)!=signature(last):
        raise ValueError(f"{system}: minimized/final PDB 原子顺序不一致")
    with mda.coordinates.DCD.DCDReader(dcd) as reader:
        if reader.n_atoms!=first.getNumAtoms() or len(reader)==0:
            raise ValueError(f"{system}: DCD 与 PDB 原子数不一致或没有完整帧")
        reader[-1]
    root=BASE / "output/05_残基编号修正"
    analyze(system,dcd,top,system!="apo",result_root=root)
    print(f"[重分析完成] {system}: {root}",flush=True)

def run(system, ns, platform_name):
    t0=time.time()
    open(f"{LOG}/md_run.log","a").close()
    sim,mod,has_lig=build(system,platform_name)
    sim.context.setVelocitiesToTemperature(300*u.kelvin)
    sim.step(10000)  # 20 ps 平衡
    log(f"[{system}] 平衡 20 ps 完成 {(time.time()-t0):.0f}s")
    dcd=f"{OBJ}/{system}_md.dcd"
    sim.reporters.append(app.DCDReporter(dcd,5000))  # 每 10 ps 一帧
    nsteps=int(ns*1000/0.002)
    log(f"[{system}] 生产 {ns} ns = {nsteps} 步")
    step_chunk=max(1,nsteps//20)
    done=0
    while done<nsteps:
        s=min(step_chunk,nsteps-done); sim.step(s); done+=s
        log(f"  {system}: {done*0.002/1000:.2f} ns ({(time.time()-t0):.0f}s)")
    with open(f"{OBJ}/{system}_final.pdb","w") as f:
        app.PDBFile.writeFile(sim.topology,sim.context.getState(getPositions=True).getPositions(),f)
    analyze(system,dcd,f"{OBJ}/{system}_minimized.pdb",has_lig)
    log(f"[完成] {system} {ns} ns 用时 {(time.time()-t0):.0f}s")

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--system",choices=["apo","niacin","DMF","MMF","all"],default="apo")
    ap.add_argument("--ns",type=float,default=5.0)
    ap.add_argument("--platform",choices=["CPU","Metal","CUDA"],default="CUDA")
    ap.add_argument("--reanalyze",action="store_true",help="只用已有 DCD 重算分析，结果写入 output/05_残基编号修正")
    a=ap.parse_args()
    systems=["apo","niacin","DMF","MMF"] if a.system=="all" else [a.system]
    for s in systems:
        reanalyze(s) if a.reanalyze else run(s,a.ns,a.platform)
    print("step64 done")

if __name__=="__main__": main()
