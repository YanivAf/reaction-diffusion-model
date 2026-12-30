"""JSON snapshot save and load."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from brusselator.parameters import Parameters
from brusselator.simulation import GridSimulation

SCHEMA_VERSION = 1


class SnapshotError(ValueError):
    """Raised when a snapshot cannot be read or is inconsistent."""


def save_snapshot(path: str | Path, simulation: GridSimulation) -> None:
    payload = {
        "schema_version": SCHEMA_VERSION,
        "parameters": simulation.parameters.as_dict(),
        "time": simulation.time,
        "iteration": simulation.iteration,
        "dt": simulation.dt,
        "x": simulation.x.tolist(),
        "y": simulation.y.tolist(),
    }
    Path(path).write_text(json.dumps(payload, indent=2), encoding="utf-8")


def load_snapshot(path: str | Path) -> GridSimulation:
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise SnapshotError(f"Cannot read snapshot: {exc}") from exc
    if payload.get("schema_version") != SCHEMA_VERSION:
        raise SnapshotError("Unsupported snapshot schema")
    try:
        parameters = Parameters.from_dict(payload["parameters"])
        x = np.asarray(payload["x"], dtype=float)
        y = np.asarray(payload["y"], dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise SnapshotError(f"Malformed snapshot: {exc}") from exc
    size = parameters.grid_size
    if x.shape != (size, size) or y.shape != (size, size):
        raise SnapshotError("Snapshot grid shape does not match parameters")
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise SnapshotError("Snapshot contains non-finite values")
    simulation = GridSimulation.create(parameters)
    simulation.x = x
    simulation.y = y
    simulation.time = float(payload.get("time", 0.0))
    simulation.iteration = int(payload.get("iteration", 0))
    simulation.dt = float(payload.get("dt", 0.0))
    simulation.history = []
    simulation._record_history()
    return simulation
