"""Actual short LAMMPS runs, not equilibrated production science."""
from materials_md import *
import tempfile
from pathlib import Path
import numpy as np
with tempfile.TemporaryDirectory() as tmp:
    for ensemble in ("nve","nvt","npt"):
        p=write_lammps(fcc_argon(),Path(tmp)/ensemble,ensemble,steps=100,equil_steps=100,stride=10)
        out=run_lammps(p)
        thermo=read_thermo(out)
        frames=read_trajectory(p.parent/"trajectory.lammpstrj")
        assert len(frames)==11 and len(frames[0])==256
        assert np.isfinite(thermo).all() and thermo[-1,0]==100
        r,g=rdf(frames,8)
        assert np.isfinite(g).all()
        if ensemble!="npt":
            t,y=msd(frames,.01)
            assert np.isfinite(y).all()
        if ensemble=="nve":
            drift=energy_drift(thermo[:,1],thermo[:,6],256)
            print("Actual short NVE benchmark:",drift)
            assert drift["max_deviation_eV_atom"]<.002
        print("Actual LAMMPS smoke run:",ensemble,"frames",len(frames))
