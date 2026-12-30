# Brusselator lab design

The scientific core is independent of the desktop UI. See [the spec](../specs/brusselator-lab.md) and [the glossary](../glossary.md).

## Interface

- `diagnose(parameters)` returns steady state, Jacobian, temporal and spatial flags, critical B, wavelength, and a regime label.
- `Trajectory` and `GridSimulation.step()` report explicit stop reasons.
- `save_snapshot(path)` and `load_snapshot(path)` persist a JSON snapshot.

## Data flow

Parameters -> diagnosis and A-B map -> homogeneous trajectory -> spatial grid -> snapshot.

## High-level design

- `parameters.py`: defaults and zero-source rules
- `model.py`: kinetics and stability
- `timestep.py`, `diffusion.py`, `trajectory.py`, `grid.py`: integration
- `io.py`: JSON snapshots
- `ui/`: parameter, trajectory, and main stages

## Deep dives

Sequential 4-neighbor diffusion, adaptive dt with snapshot retry, and a worker thread for the Qt UI are specified in the implementation plan. Kinetics increments use pre-diffusion concentrations. Diffusion-only steps still write the center gain.
