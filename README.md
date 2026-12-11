# Materials Molecular Dynamics

> **Status: planned / documentation only.** No implementation or validated results are claimed yet.

## Objective

Study temperature-dependent atomistic behavior using reproducible simulations.

## Planned technology stack

LAMMPS, Python, NumPy, ASE.

## Initial scientific case study

Begin with a Lennard-Jones reference system before using a validated perovskite force field.

## Development roadmap

- [ ] **M1:** Build reference system.
- [ ] **M2:** test timestep and energy conservation.
- [ ] **M3:** equilibrate NVT/NPT ensembles.
- [ ] **M4:** analyze RDF and MSD.
- [ ] **M5:** evaluate a documented material-specific potential.

## Scientific validation and acceptance criteria

Check energy drift, equilibration, finite-size effects and sampling uncertainty; do not infer perovskite properties from an unvalidated potential.

## Proposed repository structure

```text
src/          # reusable implementation
notebooks/    # executable examples and explanations
tests/        # numerical and software regression tests
data/         # small synthetic or licensed inputs and provenance
examples/     # reproducible workflows
docs/         # methodology and validation notes
```

## Reproducibility

The first implementation milestone will establish installation instructions, dependency versions, example inputs and test commands. Notebooks will support VS Code/Jupyter. Record units, random seeds where applicable, numerical settings and data provenance. Do not commit credentials, confidential research data or large generated outputs.

## Planned deliverables

A documented runnable workflow, automated tests, a reproducible case study and a versioned release with clearly stated scientific limitations.

## Maintainer

Paulo Ernesto Marchezi, PhD — [scientific computing portfolio](https://github.com/pauloernestom).

See the repository LICENSE for licensing terms.
