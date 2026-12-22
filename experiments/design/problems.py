"""The fixed design choices in protocol.md. Scores are all maximized."""

from dataclasses import dataclass, field
from typing import Callable

from antsolve.design.physical import PerfectGround

from antsolve.compat import solve as default_solve  # frozen NEC-2 experiments
from . import Soil, Solution, mesh_for
from .antennas import dipole, doublet, yagi


@dataclass(frozen=True)
class Problem:
    """Bind a method once with dataclasses.replace(problem, solve=solver.solve)."""

    name: str
    layout: Callable
    variables: tuple[str, ...]
    start: tuple[float, ...]
    lower: tuple[float, ...]
    upper: tuple[float, ...]
    frequency_hz: float | tuple[float, ...]
    counts: dict[str, tuple[int, ...]]
    direction: tuple[float, float] | None = None
    ground: Soil | PerfectGround | None = None
    solve: Callable[..., Solution] = field(default=default_solve, kw_only=True, repr=False)

    def mesh(self, factor=1, drive_parts=1):
        counts = {name: tuple(factor * n for n in legs) for name, legs in self.counts.items()}
        return mesh_for(*self.layout(*self.start), counts=counts, drive_parts=drive_parts)

    def evaluate(self, x, mesh):
        s = self.solve(
            *self.layout(*x), mesh=mesh, frequency_hz=self.frequency_hz, ground=self.ground
        )
        if (s.accepted_power_w <= 0).any():
            raise ArithmeticError(f"{self.name}: nonpositive accepted power")
        if self.direction is None:
            z = s.impedance_ohm
            score = -((z - 50) / (z + 50)).abs().square()
        else:
            az, el = self.direction
            score = s.gain(azimuth_deg=az, elevation_deg=el).mean()
        return score, s


PROBLEMS = (
    Problem(
        "dipole",
        dipole,
        ("length",),
        (0.5,),
        (0.42,),
        (0.56,),
        299_792_458.0,
        {"lower": (10,), "upper": (10,)},
    ),
    Problem(
        "yagi",
        yagi,
        ("reflector", "director", "spacing"),
        (0.52, 0.45, 0.2),
        (0.49, 0.4, 0.12),
        (0.56, 0.48, 0.28),
        299_792_458.0,
        {"reflector": (21,), "lower": (10,), "upper": (10,), "director": (21,)},
        (0.0, 0.0),
    ),
    Problem(
        "doublet",
        doublet,
        ("arm", "guide_x"),
        (10.0, 3.0),
        (8.0, 1.0),
        (10.0, 5.0),
        (7.1e6, 14.2e6, 28.4e6),
        {"line_a": (9, 5), "line_b": (9, 5), "left": (10,), "right": (10,)},
        (60.0, 15.0),
        Soil(13.0, 0.005),
    ),
)
