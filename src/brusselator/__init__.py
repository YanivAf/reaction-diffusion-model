"""Brusselator interactive lab."""

from brusselator.model import diagnose
from brusselator.parameters import Parameters

__all__ = ["Parameters", "diagnose"]


def main() -> None:
    from brusselator.__main__ import main as run

    run()
