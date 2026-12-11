# Materials Molecular Dynamics

v0.1.0 — ASE and LAMMPS workflows for an argon-like monatomic Lennard-Jones reference.

## Install
```bash
python -m pip install -e ".[dev]"
pytest -v
jupyter nbconvert --to notebook --execute --output-dir=/tmp notebooks/*.ipynb
```
Install LAMMPS separately (e.g. Ubuntu: sudo apt install lammps). The executable defaults to lmp.

## Actual simulation
```python
from materials_md import *
a = fcc_argon()
p = write_lammps(a, "outputs/nve", "nve")
out = run_lammps(p)
thermo = read_thermo(out)
frames = read_trajectory(p.parent / "trajectory.lammpstrj")
r,g = rdf(frames, 8)
t,y = msd(frames, .01)
print(energy_drift(thermo[:,1],thermo[:,6],len(a)))
```
Use a fresh output directory for each run. NVT and NPT are also supported. Default reference: 256 Ar atoms, FCC lattice 5.26 Å, epsilon 0.0103 eV, sigma 3.4 Å, shifted LJ cutoff 2.5 sigma, 85 K, 1 fs timestep, 1 bar target pressure (NPT). These are illustrative, not fitted material parameters. Each run starts with NVT equilibration then the selected production ensemble. Increase equilibration and production duration and check stationarity, size and timestep convergence for research.

## Analysis
RDF uses minimum-image distances and finite-N pair normalization, averaged over frames, with rmax no greater than half the shortest box edge. MSD uses sorted unwrapped positions, multiple time origins and optional center-of-mass removal; fixed cells only. NPT affine displacement correction is not implemented. Time is in ps and positions in Å; diffusion fits a user-selected linear interval with D=slope/6, converting Å²/ps to cm²/s by 1e-4. A linear fit alone does not establish diffusion; inspect ballistic, plateau and diffusive regimes and uncertainty. The default solid-like starting geometry is not a validated liquid diffusion benchmark.

Energy drift is a linear slope in eV/atom/ps plus maximum absolute deviation from initial energy per atom. Assess total energy conservation only for NVE, not thermostatted/barostatted ensembles.

## Validation
Unit tests use synthetic fixtures, not measured or simulated material properties. Notebooks generate inputs and synthetic analysis by default. A separate CI job installs LAMMPS and executes examples/real_smoke.py: actual 100-step NVE, NVT and NPT production runs after 100-step equilibration, checks trajectory and thermo parsing and finite RDF/MSD, and checks NVE maximum deviation below 0.002 eV/atom. These are short integration checks, not equilibrated production results. Run locally with python examples/real_smoke.py. CI run #6 passed all three jobs (see verified results below).

## Limitations
Monatomic orthogonal periodic boxes only. No perovskite force field, charge interactions, long-range electrostatics, uncertainty estimates or validated transport coefficients. No actual production trajectories are distributed. Generated outputs stay local. VS Code notebooks use the installed Python environment.

Maintainer: Paulo Ernesto Marchezi, PhD. See LICENSE.

## Verified runtime results — 2026-12-11

[GitHub Actions run #6](https://github.com/pauloernestom/materials-molecular-dynamics/actions/runs/48791401858), tested commit `e5ca6746588fb89470a20baf82d25455171561a1`. All three jobs and their logs were inspected.

| Job | Result |
|---|---|
| Python 3.10 | 8 passed in 0.25 s; both notebooks executed |
| Python 3.12 | 8 passed in 0.64 s; both notebooks executed |
| Actual LAMMPS integration | NVE, NVT and NPT passed; 11 frames each, 256 atoms |

Actual short NVE simulation (100 production steps, 0.1 ps, after 100 NVT equilibration steps; LAMMPS package 20251210+dfsg-1build1):

- Linear total-energy drift: -1.083096590912244e-6 eV/atom/ps.
- Maximum absolute deviation from initial total energy: 7.812499999704237e-8 eV/atom.
- Acceptance threshold: 0.002 eV/atom (passed).

These values are from actual LAMMPS job logs, not synthetic fixtures. RDF was finite for all three ensembles; fixed-cell MSD was finite for NVE and NVT. The short integration check does not establish equilibrium, long-term energy conservation, or a physical diffusion coefficient. The synthetic diffusion test is not a material prediction.
