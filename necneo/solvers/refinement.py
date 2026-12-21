"""Observed changes in named scalar measurements on explicit refinement levels."""

from collections.abc import Iterable, Mapping
from dataclasses import KW_ONLY, dataclass
from itertools import pairwise
import math
from numbers import Complex, Integral, Real
from types import MappingProxyType

import numpy as np
import torch


def _reading(value, name):
    """Take an independent, nondifferentiable scalar snapshot, retaining NaN and infinity."""
    if isinstance(value, torch.Tensor):
        if (
            value.device.type != "cpu"
            or value.layout != torch.strided
            or value.ndim
            or value.is_quantized
        ):
            raise ValueError(f"{name} must be a dense scalar CPU tensor")
        value = value.detach().item()
    if isinstance(value, (np.ndarray, np.generic)):
        if value.ndim or value.dtype.kind not in "fiuc" or np.ma.is_masked(value):
            raise ValueError(f"{name} must be a numeric scalar")
        value = value.item()
    if isinstance(value, bool) or not isinstance(value, Complex):
        raise ValueError(f"{name} must be a numeric scalar")
    try:
        return float(value) if isinstance(value, Real) else complex(value)
    except OverflowError as error:
        raise ValueError(f"{name} must fit in double precision") from error


@dataclass(frozen=True, slots=True, kw_only=True)
class Tolerance:
    """Absolute change in the observable's units and relative change as a fraction.

    Meeting either limit is sufficient. Zero for both asks for exact equality.
    """

    absolute: float = 0.0
    relative: float = 0.0

    def __post_init__(self):
        for name in ("absolute", "relative"):
            value = _reading(getattr(self, name), name)
            if isinstance(value, complex) or not math.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be finite, real and nonnegative")
            object.__setattr__(self, name, value)


@dataclass(frozen=True, slots=True, eq=False)
class RefinementSample:
    """One resolution of the same physical problem, in order of increasing level.

    The setup string is the caller's assertion of identical geometry, feed,
    materials, frequencies and observation conditions. Keep the same units
    and phase reference throughout. Scalar tensors are detached on entry.
    """

    level: int
    _: KW_ONLY
    setup: str
    values: Mapping[str, float | complex]

    def __post_init__(self):
        if isinstance(self.level, bool) or not isinstance(self.level, Integral) or self.level < 0:
            raise ValueError("level must be a nonnegative integer")
        if not isinstance(self.setup, str) or not self.setup.strip():
            raise ValueError("supply a nonempty setup identifier")
        if not isinstance(self.values, Mapping) or not self.values:
            raise ValueError("supply a nonempty mapping of observable names to scalar values")
        if any(not isinstance(name, str) or not name.strip() for name in self.values):
            raise ValueError("observable names must be nonempty strings")
        values = {name: _reading(value, name) for name, value in self.values.items()}
        object.__setattr__(self, "values", MappingProxyType(values))
        object.__setattr__(self, "level", int(self.level))


@dataclass(frozen=True, slots=True)
class RefinementChange:
    """A signed difference, finer minus coarser, with its magnitude and fraction.

    sign_change compares the two real readings, independent of tolerance.
    Complex numbers have no sign. Request a real or imaginary component
    separately if its sign matters. Nonfinite comparisons have no metrics.
    """

    before: int
    after: int
    delta: float | complex | None
    absolute: float | None
    relative: float | None
    sign_change: bool | None
    met: bool


@dataclass(frozen=True, slots=True, eq=False)
class RefinementReport:
    """All requested comparisons. A quiet sequence can still have a common bias."""

    samples: tuple[RefinementSample, ...]
    tolerances: Mapping[str, Tolerance]
    changes: Mapping[str, tuple[RefinementChange, ...]]

    @property
    def unresolved(self) -> tuple[str, ...]:
        """Observables missing two quiet final steps or with any nonfinite comparison."""
        return tuple(
            name
            for name, steps in self.changes.items()
            if len(steps) < 2
            or any(step.delta is None for step in steps)
            or not all(step.met for step in steps[-2:])
        )

    @property
    def met(self) -> bool:
        """Whether the requested changes were small on the tested levels."""
        return not self.unresolved


def _change(before, after, name, tolerance):
    a, b = before.values[name], after.values[name]
    delta = b - a
    # hypot returns infinity even when the magnitude of a finite complex
    # reading overflows. Never accept an indeterminate relative comparison.
    magnitudes = [math.hypot(z.real, z.imag) for z in (a, b, delta)]
    if not all(map(math.isfinite, magnitudes)):
        return RefinementChange(before.level, after.level, None, None, None, None, False)
    scale = max(magnitudes[:2])
    absolute = magnitudes[2]
    relative = absolute / scale if scale else 0.0
    sign = None if isinstance(a, complex) or isinstance(b, complex) else a < 0 < b or b < 0 < a
    met = absolute <= tolerance.absolute or (
        tolerance.relative > 0 and relative <= tolerance.relative
    )
    return RefinementChange(before.level, after.level, delta, absolute, relative, sign, met)


def check_refinement(
    samples: Iterable[RefinementSample], *, tolerances: Mapping[str, Tolerance]
) -> RefinementReport:
    """Compare scalar observables without selecting a mesh or running a solver.

    Supply samples in strictly increasing refinement order. The same setup
    identifier and exactly the requested names must appear at every level.
    For values a and b, compare |b-a| with the larger of the absolute limit
    and the relative limit times max(|a|, |b|). Two zeros have zero change.
    A sign change is recorded independently, including near a null.

    Every observable must meet its limits on the final two adjacent steps.
    One or two levels provide insufficient evidence. Any nonfinite reading
    or unrepresentable change leaves that observable unresolved throughout.
    Passing only describes these changes. It cannot detect a shared bias or
    establish physical accuracy.
    """
    if not isinstance(tolerances, Mapping) or not tolerances:
        raise ValueError("supply a tolerance for each requested observable")
    limits = dict(tolerances)
    if not all(isinstance(limit, Tolerance) for limit in limits.values()):
        raise ValueError("each observable needs a Tolerance")
    rows = []
    for sample in samples:
        if not isinstance(sample, RefinementSample):
            raise ValueError("expected a RefinementSample at each level")
        if sample.values.keys() != limits.keys():
            raise ValueError("sample names must match the requested tolerances")
        if rows and sample.setup != rows[0].setup:
            raise ValueError("refinement requires the same physical setup at each level")
        if rows and sample.level <= rows[-1].level:
            raise ValueError("refinement levels must be strictly increasing")
        rows.append(sample)
    if not rows:
        raise ValueError("supply at least one refinement sample")
    changes = {
        name: tuple(_change(a, b, name, limit) for a, b in pairwise(rows))
        for name, limit in limits.items()
    }
    return RefinementReport(tuple(rows), MappingProxyType(limits), MappingProxyType(changes))
