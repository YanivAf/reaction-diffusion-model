"""Brusselator interactive lab."""

from brusselator.io import load_snapshot, save_snapshot
from brusselator.model import diagnose
from brusselator.parameters import Parameters
from brusselator.simulation import GridSimulation
from brusselator.trajectory import Trajectory

__all__ = [
    "GridSimulation",
    "Parameters",
    "Trajectory",
    "diagnose",
    "load_snapshot",
    "save_snapshot",
]


def main() -> None:
    from brusselator.__main__ import main as run

    run()
