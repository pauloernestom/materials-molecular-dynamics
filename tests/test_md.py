import numpy as np
import pytest
from ase import Atoms
from materials_md import *

@pytest.mark.parametrize("ensemble",["nve","nvt","npt"])
def test_inputs(tmp_path,ensemble):
    a=fcc_argon()
    assert len(a)==256
    p=write_lammps(a,tmp_path,ensemble)
    assert f"fix production all {ensemble}" in p.read_text()
    assert (tmp_path/"atoms.data").exists()

def test_rdf():
    a=Atoms("Ar2",positions=[[0,0,0],[2,0,0]],cell=[10]*3,pbc=True)
    r,g=rdf([a],4,4)
    assert np.count_nonzero(g)==1
    assert g[2]==pytest.approx(1000/(4*np.pi/3*(27-8)))

def test_msd():
    frames=[Atoms("Ar2",positions=[[i,0,0],[-i,0,0]],cell=[10]*3,pbc=True) for i in range(5)]
    t,y=msd(frames,1)
    np.testing.assert_allclose(y,t*t)
    frames[-1].set_cell([11]*3)
    with pytest.raises(ValueError): msd(frames,1)

def test_diffusion():
    t=np.arange(10.)
    d=diffusion(t,6*.2*t,2)
    assert d["D_A2_ps"]==pytest.approx(.2)
    assert d["D_cm2_s"]==pytest.approx(2e-5)

def test_energy():
    t=np.arange(10.)
    r=energy_drift(t,-10+.01*t,10)
    assert r["drift_eV_atom_ps"]==pytest.approx(.001)

def test_thermo(tmp_path):
    p=tmp_path/"log"
    p.write_text("Step Time Temp Press PotEng KinEng TotEng Volume\n0 0 85 1 -2 1 -1 100\nLoop time of 1\n")
    assert read_thermo(p).shape==(1,8)
