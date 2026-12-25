"""Bounded sensitivity study using one physical wire solve callable throughout."""

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from functools import partial
from itertools import islice
from numbers import Integral
from typing import Literal
import warnings

import torch

from ..kernels.domain import MeshContactError
from ..solvers import _default_solve
from .mesh import Mesh
from .physical import PerfectGround, Scalar, SeriesLoad, Soil, Voltage, Wire, _real
from .solver import Solution, _GroundModel, _real as _real_tensor

Direction = tuple[float, float]


class StabilityWarning(UserWarning):
    """The requested changes remain unresolved within the stated budget."""


@dataclass(frozen=True)
class Sample:
    """Port measurements and linear gains in the requested direction order."""

    hz: float
    impedance_ohm: complex
    accepted_w: float
    gain: tuple[float, ...]


@dataclass(frozen=True)
class Trial:
    """One batched solve. `factor` multiplies the seed counts on ordinary legs.

    `parts` is the actual number of drive segments. A failed trial records
    the error and has no samples.
    """

    factor: int
    parts: int
    segments: int
    samples: tuple[Sample, ...]
    error: str | None = None


@dataclass(frozen=True)
class Change:
    """Largest relative change and the exact comparison that produced it."""

    fraction: float
    factor: int
    parts: int
    hz: float
    direction: Direction | None


@dataclass(frozen=True)
class Check:
    """A candidate and the largest changes across its comparison meshes."""

    candidate: Trial
    impedance: Change | None
    gain: Change | None

    @property
    def worst(self) -> float | None:
        if self.impedance is None:
            return None
        return max(self.impedance.fraction, self.gain.fraction if self.gain else 0.0)


@dataclass(frozen=True, eq=False)
class MeshStudy:
    """Selected solution, raw trials and comparisons on a fixed physical layout.

    Use `met` to check the request and `selected` to inspect its limiting
    measurements. A study stops at `target`, `max_solves` or `max_segments`.
    Its observations apply only to this layout, solver, sweep and set of cuts.
    """

    solution: Solution
    stability: float
    directions: tuple[Direction, ...]
    trials: tuple[Trial, ...]
    checks: tuple[Check, ...]
    selected: Check
    stop: Literal["target", "max_solves", "max_segments"]

    @property
    def mesh(self) -> Mesh:
        return self.solution.mesh

    @property
    def unresolved(self) -> tuple[str, ...]:
        """Requested measurements without a passing comparison."""
        requested = {"impedance": self.selected.impedance}
        if self.directions:
            requested["gain"] = self.selected.gain
        return tuple(k for k, v in requested.items() if v is None or v.fraction > self.stability)

    @property
    def met(self) -> bool:
        """Whether every requested measurement met the observed change target."""
        return not self.unresolved


def relative(a, b):
    scale = max(abs(a), abs(b))
    return abs(b - a) / scale if scale else 0.0


@torch.inference_mode()
def _sample(wires, source, mesh, hz, ground, directions, factor, *, solve, loads=()):
    def record(samples=(), error=None):
        return Trial(factor, mesh.drive_parts, mesh.segment_count, samples, error)

    try:
        options = {"loads": loads} if loads else {}
        s = solve(wires, source, frequency_hz=hz, ground=ground, mesh=mesh, **options)
        power = s.accepted_power_w
        if (power <= 0).any():
            raise ArithmeticError("nonpositive accepted power")
        if s.mesh != mesh:
            raise ValueError("solve must use the supplied mesh for each trial")
        frequencies = s.frequency_hz.flatten().tolist()
        if directions:
            az, el = zip(*directions, strict=True)
            gain = s.gain(azimuth_deg=az, elevation_deg=el).reshape(len(frequencies), -1).tolist()
        else:
            gain = [()] * len(frequencies)
        rows = zip(
            frequencies,
            s.impedance_ohm.flatten().tolist(),
            power.flatten().tolist(),
            gain,
            strict=True,
        )
        return record(tuple(Sample(f, z, p, tuple(g)) for f, z, p, g in rows)), s
    except (ArithmeticError, torch.linalg.LinAlgError, MeshContactError) as error:
        return record(error=str(error) or type(error).__name__), None


def _probes(steps, *, double=False):
    """Change the ordinary counts, the drive count, then both together."""
    k = 1
    for _ in range(steps):
        finer = 2 * k if double else k + 1
        yield finer, k
        yield k, finer
        yield finer, finer
        k = finer


def _sweep(wires, source, mesh, hz, ground, directions, probes, *, solve=_default_solve, loads=()):
    """Solve the seed once, then each specified pair of multipliers in order."""
    loads = tuple(loads)
    if not callable(solve):
        raise ValueError("pass a solve function, for example solve=method.solve")
    seed = _sample(wires, source, mesh, hz, ground, directions, 1, solve=solve, loads=loads)
    yield seed
    _, result = seed
    if result is not None:
        # Reuse this solve's physical snapshot, including its resolved drive radius.
        wires, source, hz = result.wires, result.source, result.frequency_hz
        if loads:
            # A load belongs to a pair of Point objects, even at identical coordinates.
            loads = result.loads
    for m, p in probes:
        cuts = mesh.subdivide(wire_factor=m, drive_factor=p)
        yield _sample(wires, source, cuts, hz, ground, directions, m, solve=solve, loads=loads)


def _check(candidate, probes, directions):
    if candidate.error or any(t.error for t in probes):
        return Check(candidate, None, None)
    z, gain = [], []
    for probe in probes:
        for a, b in zip(candidate.samples, probe.samples, strict=True):
            if a.hz != b.hz:
                raise ValueError("mesh checks require identical frequency grids")
            key = probe.factor, probe.parts, a.hz
            z.append(Change(relative(a.impedance_ohm, b.impedance_ohm), *key, None))
            for i, direction in enumerate(directions):
                gain.append(Change(relative(a.gain[i], b.gain[i]), *key, direction))

    def worst(changes):
        return max(changes, key=lambda c: c.fraction, default=None)

    return Check(candidate, worst(z), worst(gain))


def _choose(runs, stability, directions, limit):
    """Consume only complete comparisons. Reuse the last probe as the next candidate."""
    runs = iter(runs)
    candidate, solution = next(runs)
    trials, checks = [candidate], []
    usable = (candidate, solution) if solution is not None else None
    best, chosen = None, None
    # Refine the ordinary wires, the drive and then both together.
    while group := list(islice(runs, 3)):
        if len(group) != 3:
            raise ValueError("incomplete comparison")
        for t, s in group:
            trials.append(t)
            if usable is None and s is not None:
                usable = t, s
        check = _check(candidate, [t for t, _ in group], directions)
        checks.append(check)
        if check.worst is not None and (best is None or check.worst < best.worst):
            best, chosen = check, solution
            if best.worst <= stability:
                limit = "target"
                break
        candidate, solution = group[-1]

    if usable is None:
        raise ArithmeticError(f"No usable solution in {len(trials)} trials. {trials[0].error}")
    if best is None:
        trial, chosen = usable
        best = Check(trial, None, None)
    return MeshStudy(chosen, stability, directions, tuple(trials), tuple(checks), best, limit)


def _angle(value: Scalar, name: str) -> float:
    """Snapshot one direction component using the same tensor checks as gain."""
    if isinstance(value, torch.Tensor):
        if value.ndim:
            raise ValueError(f"{name} must be a scalar")
        return _real_tensor(value, name).item()
    return _real(value, name)


def optimize_mesh(
    wires: Mapping[str, Wire],
    source: Voltage,
    *,
    mesh: Mesh,
    frequency_hz,
    stability: float,
    ground: Soil | PerfectGround | None = None,
    ground_model: _GroundModel | None = None,
    solve: Callable[..., Solution] = _default_solve,
    loads: Iterable[SeriesLoad] = (),
    directions: Iterable[Iterable[Scalar]] = (),
    growth: Literal["double", "increment"] = "double",
    max_solves: int = 10,
    max_segments: int = 512,
) -> MeshStudy:
    """Choose the smallest tested mesh meeting an observed change target.

    Test complex impedance at every frequency. Supply (azimuth, elevation)
    pairs in degrees to also test linear gain. A real CPU tensor of shape
    (N, 2) works too. The study records fixed angles. A target of 0.01 means 1%.
    Challenge each candidate with finer ordinary cuts, a finer division of
    the drive, and both changes together.
    By default double counts at each step. Use growth="increment" to
    try successive integer multiples of the seed instead. The budget counts
    the seed plus three batched solves per complete step.
    An unresolved study emits StabilityWarning and returns the candidate
    with the smallest worst change, or the first usable trial if there is
    no complete comparison. Check study.met before using the result.

    Mesh selection uses the default solver. Pass solve=NEC2().solve for compatibility.
    With Soil, pass the same ground_model here and in the final solve.
    Supply loads separately so their endpoints follow the frozen layout.
    Trial solutions use inference mode. Reuse study.mesh in a fresh
    differentiable solve with the same method after the search.
    """
    stability = _real(stability, "stability")
    if stability <= 0:
        raise ValueError("stability must be a positive finite fraction")
    if growth not in ("double", "increment"):
        raise ValueError("growth must be double or increment")
    for n in (max_solves, max_segments):
        if not isinstance(n, Integral) or isinstance(n, bool) or n < 1:
            raise ValueError("budgets must be positive integers")
    if not isinstance(mesh, Mesh):
        raise ValueError("provide an initial mesh")
    if mesh.round_orders:
        raise ValueError("optimize_mesh supports wire meshes only. Refine round surfaces explicitly.")
    if isinstance(directions, torch.Tensor) and (
        directions.ndim != 2 or directions.shape[1] != 2 or directions.layout != torch.strided
    ):
        raise ValueError("tensor directions must be a dense (N, 2) array of angle pairs")
    angles = []
    lower = -90 if ground is None else 0
    for pair in directions:
        try:
            az, el = pair
        except (TypeError, ValueError) as exc:
            raise ValueError("directions must contain (azimuth, elevation) pairs") from exc
        az, el = _angle(az, "azimuth"), _angle(el, "elevation")
        if not lower <= el <= 90:
            raise ValueError(f"expected elevations in [{lower}, 90] degrees")
        angles.append((az, el))
    directions = tuple(angles)

    size = mesh.segment_count
    if size > max_segments:
        raise ValueError("the seed exceeds max_segments")
    by_calls = (int(max_solves) - 1) // 3
    factor_limit = int(max_segments) // size
    by_size = factor_limit.bit_length() - 1 if growth == "double" else factor_limit - 1
    limit = "max_solves" if by_calls <= by_size else "max_segments"
    probes = _probes(min(by_calls, by_size), double=growth == "double")
    if ground_model is not None:
        solve = partial(solve, ground_model=ground_model)
    runs = _sweep(
        wires, source, mesh, frequency_hz, ground, directions, probes, solve=solve, loads=loads
    )
    study = _choose(runs, stability, directions, limit)
    if not study.met:
        observed = study.selected.worst
        detail = (
            "no complete comparison" if observed is None else f"worst change {100*observed:.4g}%"
        )
        warnings.warn(
            f"{limit} reached after {len(study.trials)} solves. "
            f"{', '.join(study.unresolved)} unresolved at {100*study.stability:.4g}% ({detail}).",
            StabilityWarning,
            stacklevel=2,
        )
    return study
