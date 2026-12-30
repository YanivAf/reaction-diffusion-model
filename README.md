# Brusselator interactive lab

Desktop lab for Claude Aflalo's Brusselator reaction-diffusion analysis, originally written at Ben Gurion University.

The original BASIC program no longer runs. This Python lab restores the same outcome: diagnose stability, watch the homogeneous trajectory, then run the spatial grid and save the state. The numerics keep the original sequential update and adaptive timestep so results stay comparable.

## Prerequisites

- [uv](https://docs.astral.sh/uv/getting-started/installation/)
- A desktop session. The lab opens a PySide6 window.
- On Linux, the Qt runtime libraries for the display server.

Install uv on macOS or Linux:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

On macOS, Homebrew also works: `brew install uv`. On Windows:

```powershell
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

Python 3.14 is pinned in `.python-version`. `uv sync` installs that interpreter if it is missing. The package requires Python 3.12 or newer.

On Debian or Ubuntu, install the Qt libraries the window loads at startup:

```bash
sudo apt install libgl1 libegl1 libxkbcommon-x11-0 libxcb-cursor0 libxcb-icccm4 libxcb-image0 libxcb-keysyms1 libxcb-randr0 libxcb-render-util0 libxcb-shape0 libfontconfig1
```

macOS and Windows wheels already include the Qt runtime.

## Setup

From the repository root:

```bash
uv sync
uv run pytest
uv run python -m brusselator
```

## Commands

Install the environment and editable package:

```bash
uv sync
```

Launch the lab:

```bash
uv run python -m brusselator
uv run brusselator
```

Run the tests:

```bash
uv run pytest
uv run pytest tests/test_model.py
uv run pytest tests/test_numerics.py
uv run pytest tests/test_ui.py
```

Lint:

```bash
uv run ruff check src tests
```

Turn on debug logs for pause, stop, restart, and the grid worker:

```bash
BRUSSELATOR_LOG=DEBUG uv run python -m brusselator
```

UI tests already run offscreen and set `BRUSSELATOR_LOG=DEBUG`.

## Lab flow

A person sets A, B, rates, diffusion, and setup flags, then reads the A-B stability map and the diagnosis. Parameters, Trajectory, and Grid are navigation buttons. Moving to Trajectory or Grid accepts the current parameters.

Defaults: A=1.5, B=4.1, all rates 1, Dx=1, Dy=4, torus on. That point is temporally and spatially unstable, so the intended demo is oscillation plus pattern formation.

Zero A, B, or any rate switches the lab to diffusion only. Kinetics and diffusion both off is rejected.

On the grid stage the person can pause, step, restart, inspect a cell, save a JSON snapshot, or load one. Clicking a cell on the X heatmap edits that cell's X concentration. Clicking a cell on the Y heatmap edits that cell's Y concentration. Reset restores the default parameters.

## Architecture

The scientific core does not import Qt. The desktop UI calls that core.

```
Parameters
    -> diagnose() and the A-B map
    -> Trajectory          well-mixed orbit
    -> GridSimulation      sequential reaction-diffusion
    -> JSON snapshot
```

`src/brusselator/` is the package. `legacy/` holds the original BASIC listings and the later heatmap-only Python animation.

### Scientific core

| Module | Role |
| --- | --- |
| `parameters.py` | Defaults, grid size, and the zero-source rule that turns kinetics off |
| `model.py` | Kinetics, steady state, Jacobian, temporal and spatial flags, critical B, wavelength, regime label, A-B map samples |
| `timestep.py` | Characteristic times and the proposed `dt` |
| `diffusion.py` | Sequential 4-neighbor diffusion in BASIC scan order |
| `grid.py` | Field initialization and min/max/mean statistics |
| `trajectory.py` | Homogeneous integration, period count, and stop reasons |
| `simulation.py` | One grid step: snapshot, diffuse, react, retry or restore |
| `io.py` | JSON snapshot save and load, schema version 1 |

Public imports from `brusselator` are `Parameters`, `diagnose`, `Trajectory`, `GridSimulation`, `save_snapshot`, and `load_snapshot`.

### Desktop UI

`ui/app.py` is the PySide6 lab. `ui/icon.png` is the process icon: the X field from a default high-resolution grid after patterns have formed, drawn with the same viridis map as the grid stage.

The window has three stages:

1. **Parameters.** Feeds, rates, diffusion, and setup on the left. The A-B map and four diagnosis cards on the right: reactions and formulas, steady state, Jacobian, and stability. Map axes stay at A 0-4 and B 0-10 unless a feed goes past that window. Clicking the map sets A and B.
2. **Trajectory.** Well-mixed X-Y orbit. Click the plane to restart from a new point.
3. **Grid.** X and Y heatmaps, a probe-versus-time trace, pause, step, restart, save, and load. Clicking a cell on X or Y opens an editor for that species at the clicked cell. The grid runs on a worker thread so the window stays responsive.

`__main__.py` and the `brusselator` console script both call `ui.app.run()`.

## Numerics

The lab keeps the BASIC scheme rather than a simultaneous Laplacian.

- Diffusion uses the four cardinal neighbors. Diagonal coupling stays off.
- Neighbor writes happen immediately, in scan order, on the live arrays.
- Kinetics increments use the concentrations from before that cell's diffusion.
- A kinetics-off step still writes the post-diffusion center.
- `dt` is a fraction of the shortest characteristic time: 0.1 on the trajectory, 0.2 on the grid.
- A rejected step restores the pre-step field and retries at half `dt`. After the retry cap the step raises instead of looping.
- A completed step that goes negative is rejected. Values are not clipped.
- Main-grid characteristic time uses the previous step's max X and Y.
- Grid init with kinetics and diffusion starts at the steady state and applies `0.2 * n * n` random perturbations of `1.5 * Xss` on X, using the chosen seed.
- Default grid is 25x25. High resolution is 50x50.
- Torus on wraps the borders. Torus off uses a closed border.

The A-B map classifies each sample as stable, temporal instability, spatial instability, or both. The current map window does not rescale when only A or B change, because the regime boundaries depend on rates and diffusion.

## Diagnosis

`diagnose(parameters)` returns:

- steady state `Xss = k1 A / k4`, `Yss = k2 k4 B / (k1 k3 A)`
- Jacobian entries, trace, and determinant
- temporal instability when the well-mixed rest state is not attracting
- spatial instability when diffusion can destroy the uniform state
- critical B for temporal and spatial onset, and the critical wavelength
- a regime sentence used by the Stability card

## Snapshots

Save writes parameters, time, iteration, `dt`, and the X and Y fields as JSON. Load rebuilds a `GridSimulation`. A missing file, invalid JSON, or unknown schema is rejected.

## Tests

`tests/test_model.py` pins steady state, Jacobian, default instability, critical B, the zero-source rule, and map coverage.

`tests/test_numerics.py` pins torus indexing, sequential diffusion, snapshot restore, retry cap, kinetics from pre-diffusion values, trajectory period and steady-state stop, seeded grid init, snapshot round-trip, cell concentration edits, and diffusion toward the grid mean.

`tests/test_ui.py` pins the process icon, tab navigation, standard chart colors, sharp map boundaries, fixed map axes, setup visibility, diagnosis cards, reset, restart, pause, grid concentration editing, and return to parameters.

The repository has no coverage gate.

## Docs

- [`docs/glossary.md`](docs/glossary.md): Brusselator, steady state, temporal instability, spatial instability, diffusive instability, torus
- [`docs/specs/brusselator-lab.md`](docs/specs/brusselator-lab.md): problem and lab flow
- [`docs/design/brusselator-lab.md`](docs/design/brusselator-lab.md): package map and data flow
- [`docs/lean-canvas.md`](docs/lean-canvas.md): known problem and audience

## Legacy

- `legacy/brunew.txt` and `legacy/brunewqbas.bas`: original BASIC lab
- `legacy/brusselator.py`: later heatmap-only animation

## Limits

The sequential 25x25 or 50x50 Python grid is the teaching scheme, not a high-performance solver. Pattern formation at the defaults is expected, but the perturbation is random, so two runs with different seeds will not match pixel for pixel.
