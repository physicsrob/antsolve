"""Public, immutable measurements for solved and saved structures."""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

import numpy as np

from .coupling import Coupling
from .kernels import Geometry
from .kernels.arrays import SnapshotRecord
from .networks import Asymmetry, Network
from .ngf import SavedGreen
from .pattern import Pattern
from .requests import Execution, Grid, Program
from .summaries import ImpedanceSweep, ReceivingPattern


@dataclass(frozen=True)
class Port:
    """A source or terminal phasor pair in V and A. Segment is absolute, one-based."""

    tag: int
    segment: int
    voltage: complex
    current: complex

    @property
    def impedance(self) -> complex:
        return self.voltage / self.current

    @property
    def admittance(self) -> complex:
        return self.current / self.voltage

    @property
    def power(self) -> float:
        return 0.5 * (self.voltage * self.current.conjugate()).real


@dataclass(frozen=True)
class Solution(SnapshotRecord):
    """Wire currents in A, line charge in C/m and powers in W.

    Patch currents are Cartesian surface densities in A/m, one (x,y,z)
    triple per patch. Wire-only jobs return an empty (0,3) array.
    Geometry is normalized to the wavelength in metres. Source currents
    include the external circuit. Terminal currents describe the wire only.
    Network pivot warnings give one-based elimination steps and squared
    pivot magnitudes in the floating-terminal equations.
    With an incident wave there are no ports or feed-based power budget.
    The accepted and radiated power attributes are then None.
    Feed-based power is signed. Negative total power on a passive model
    calls for checking the geometry and numerical resolution before use.
    """

    geometry: Geometry
    currents: np.ndarray
    patch_currents: np.ndarray
    charge: np.ndarray
    ports: tuple[Port, ...]
    accepted: float | None
    loss: float
    network_loss: float
    networks: tuple[Network, ...]
    terminals: tuple[Port, ...]
    kcl_error: float
    fill_seconds: float
    factor_seconds: float
    multiply_loaded: bool
    asymmetry: Asymmetry | None = None
    network_pivots: tuple[tuple[int, float], ...] = ()

    @property
    def radiated(self) -> float | None:
        if self.accepted is None:
            return None
        return self.accepted - self.loss - self.network_loss


@dataclass(frozen=True)
class Observation(SnapshotRecord):
    """RP points are (theta, phi) in degrees and values are complex rE in V.

    RP 1 returns (rho in m, phi in degrees, z in m) with complex theta,
    phi and radial E in V/m at that point, including propagation phase.
    NE/NH points are Cartesian metres and values are complex XYZ components
    in V/m or A/m. RP 0 and RP 2 through 6 include a pattern.
    """

    grid: Grid
    points: np.ndarray
    values: np.ndarray
    pattern: Pattern | None = None


@dataclass(frozen=True, kw_only=True)
class _Calculation:
    """Method and internal cuts that produced a run or one of its actions."""

    solver: str = "nec2"
    subdivisions: int | tuple[int, ...] = 1

    def __post_init__(self):
        if not (
            isinstance(self.solver, str) and self.solver.isascii() and self.solver.isidentifier()
        ):
            raise ValueError("expected a solver identifier")
        parts = self.subdivisions if isinstance(self.subdivisions, tuple) else (self.subdivisions,)
        if not parts or any(type(n) is not int or n < 1 for n in parts):
            raise ValueError("expected positive integer subdivisions")


@dataclass(frozen=True)
class Result(_Calculation):
    """One requested action. Multiple observations can share a solution."""

    execution: Execution
    solution: Solution
    observations: tuple[Observation, ...]
    coupling: tuple[Coupling, ...] = ()
    impedance_sweep: ImpedanceSweep | None = None
    receiving: ReceivingPattern | None = None
    added_unknowns: int = 0

    @property
    def frequency_mhz(self) -> float:
        return self.execution.model.f

    @property
    def impedances(self) -> tuple[complex, ...]:
        return tuple(port.impedance for port in self.solution.ports)


@dataclass(frozen=True)
class GreenResult(_Calculation):
    """A WG factorization has no drive, feed, currents or power budget."""

    execution: Execution
    file: SavedGreen
    fill_seconds: float
    factor_seconds: float
    multiply_loaded: bool

    @property
    def geometry(self):
        return self.file.geometry


Action = Result | GreenResult


def checked_actions(
    program: Program, actions: Iterable[Action], *, calculation: _Calculation | None = None
) -> Iterator[Action]:
    """Bind each result to its scheduled execution without buffering a sweep."""
    stream = iter(actions)
    missing = object()
    signature = None if calculation is None else (calculation.solver, calculation.subdivisions)
    for event in program.executions:
        action = next(stream, missing)
        expected = GreenResult if event.writes_green else Result
        # execute() attaches the exact event, even for repeated frequencies
        # or shared solutions. Never compare tensors or green factors here.
        if not isinstance(action, expected) or action.execution is not event:
            reason = "missing" if action is missing else "mismatched"
            raise ValueError(
                f"{reason} {expected.__name__} for job {event.job}, action {event.ordinal} "
                f"at line {event.trigger.line} ({event.trigger.code})"
            )
        # Two executions of a parsed program share the same event objects.
        # Neither reports nor plot files may combine results from different methods.
        if signature is None:
            signature = action.solver, action.subdivisions
        elif signature != (action.solver, action.subdivisions):
            raise ValueError(
                f"mismatched solver or subdivisions for job {event.job}, action {event.ordinal}"
            )
        if isinstance(action, GreenResult):
            saved = action.file
            if (
                not isinstance(saved, SavedGreen)
                or saved.dialect != program.dialect
                or not saved._matches(event.model, action.solver, action.subdivisions)
            ):
                raise ValueError(
                    f"mismatched saved file for job {event.job}, action {event.ordinal}"
                )
        yield action
    if next(stream, missing) is not missing:
        raise ValueError("extra result after the final scheduled action")
