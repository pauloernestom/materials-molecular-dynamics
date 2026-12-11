"""Argon-like LJ reference in LAMMPS metal units: eV, Å, ps, bar."""
from pathlib import Path
import subprocess
import numpy as np
from ase.build import bulk
from ase.io import write, read

def fcc_argon(repeats=4,a=5.26):
    if not isinstance(repeats,int) or repeats<1 or not np.isfinite(a) or a<=0:
        raise ValueError("Invalid cell")
    return bulk("Ar","fcc",a=a,cubic=True).repeat((repeats,)*3)

def write_lammps(atoms,directory,ensemble="nve",steps=2000,equil_steps=2000,temperature=85.,pressure=1.,dt=.001,seed=12345,stride=10,epsilon=.0103,sigma=3.4):
    ensemble=ensemble.lower()
    if ensemble not in {"nve","nvt","npt"}: raise ValueError("Unknown ensemble")
    if any(not isinstance(v,int) or v<1 for v in (steps,equil_steps,seed,stride)): raise ValueError("Positive integer settings required")
    if not np.isfinite([temperature,pressure,dt,epsilon,sigma]).all() or min(temperature,dt,epsilon,sigma)<=0: raise ValueError("Invalid parameters")
    if set(atoms.get_chemical_symbols())!={"Ar"} or not all(atoms.pbc) or not np.allclose(atoms.cell.array,np.diag(atoms.cell.lengths())): raise ValueError("Orthogonal periodic monatomic Ar required")
    cutoff=2.5*sigma
    if min(atoms.cell.lengths())<=2*cutoff: raise ValueError("Box too small for cutoff")
    root=Path(directory).resolve()
    root.mkdir(parents=True,exist_ok=True)
    write(root/"atoms.data",atoms,format="lammps-data",atom_style="atomic",masses=True,units="metal")
    fix={"nve":"nve","nvt":f"nvt temp {temperature} {temperature} {100*dt}","npt":f"npt temp {temperature} {temperature} {100*dt} iso {pressure} {pressure} {1000*dt}"}[ensemble]
    p=root/"in.lammps"
    p.write_text(f"""units metal
atom_style atomic
boundary p p p
read_data atoms.data
pair_style lj/cut {cutoff}
pair_coeff 1 1 {epsilon} {sigma}
pair_modify shift yes
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
timestep {dt}
velocity all create {temperature} {seed} mom yes rot no dist gaussian
thermo {stride}
thermo_style custom step time temp press pe ke etotal vol
fix equil all nvt temp {temperature} {temperature} {100*dt}
run {equil_steps}
unfix equil
reset_timestep 0
fix production all {fix}
dump traj all custom {stride} trajectory.lammpstrj id type xu yu zu
dump_modify traj sort id format float %.16g
run {steps}
""")
    return p

def run_lammps(path,executable="lmp",launcher=(),timeout=None):
    p=Path(path).resolve()
    out=p.parent/"stdout.txt"
    with out.open("x") as f:
        subprocess.run([*launcher,executable,"-in",p.name],cwd=p.parent,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=timeout)
    if "Total wall time:" not in out.read_text(errors="replace"): raise RuntimeError("Incomplete LAMMPS output")
    return out

def read_trajectory(path):
    """ASE reads sorted unwrapped xu/yu/zu positions in Å."""
    frames=read(path,index=":",format="lammps-dump-text",specorder=["Ar"],units="metal")
    if not frames or any(len(a)!=len(frames[0]) for a in frames): raise ValueError("Inconsistent trajectory")
    return frames

def read_thermo(path):
    """Return last completed thermo block (production), columns Step Time Temp Press PotEng KinEng TotEng Volume."""
    blocks=[]
    current=None
    for line in Path(path).read_text().splitlines():
        s=line.split()
        if s==["Step","Time","Temp","Press","PotEng","KinEng","TotEng","Volume"]:
            current=[]
        elif current is not None:
            if line.startswith("Loop time"):
                if current: blocks.append(np.array(current))
                current=None
            else:
                try:
                    if len(s)==8: current.append([float(x) for x in s])
                except ValueError: pass
    if not blocks: raise ValueError("No completed thermo block")
    return blocks[-1]
