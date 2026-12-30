"""Lab parameters and setup flags."""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace


@dataclass(frozen=True)
class Parameters:
    """Feed concentrations, rates, diffusion, and setup flags."""

    A: float = 1.5
    B: float = 4.1
    k1: float = 1.0
    k2: float = 1.0
    k3: float = 1.0
    k4: float = 1.0
    Dx: float = 1.0
    Dy: float = 4.0
    kinetics: bool = True
    diffusion: bool = True
    torus: bool = True
    initialize: bool = True
    average_display: bool = True
    high_res: bool = False
    seed: int = 1

    @property
    def grid_size(self) -> int:
        return 50 if self.high_res else 25

    def with_updates(self, **changes: object) -> Parameters:
        return replace(self, **changes)

    def as_dict(self) -> dict[str, object]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, object]) -> Parameters:
        known = {field: data[field] for field in cls.__dataclass_fields__ if field in data}
        return cls(**known)  # type: ignore[arg-type]


def apply_zero_source_rules(parameters: Parameters) -> Parameters:
    """Zero A, B, or any rate constant switches the lab to diffusion only."""

    rates = (parameters.k1, parameters.k2, parameters.k3, parameters.k4)
    if parameters.A == 0 or parameters.B == 0 or any(rate == 0 for rate in rates):
        return parameters.with_updates(
            kinetics=False,
            k1=0.0,
            k2=0.0,
            k3=0.0,
            k4=0.0,
            average_display=False,
            initialize=True,
        )
    return parameters
