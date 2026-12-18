"""NEC-2 COUPLE calculations for voltage-driven wires."""

import cmath
import math
from dataclasses import dataclass
from itertools import combinations

import numpy as np

Segment = tuple[int, int, int]


@dataclass(frozen=True)
class Coupling:
    """One directed CP pair with load on the second segment.

    Each identity is (declared tag, ordinal within tag, absolute segment).
    The coefficient is NEC's dimensionless C. The maximum power transfer is
    reported in dB, and the two complex impedances are in ohms.
    """

    first: Segment
    second: Segment
    db: float
    load_impedance: complex
    input_impedance: complex
    coefficient: float


def _pair(first, second, y11, y12, y22):
    # COUPLE squares the complex mutual admittance before taking magnitudes.
    square = y12 * y12
    magnitude = abs(square)
    c = magnitude / (2 * y11.real * y22.real - square.real)
    if not 0 < c <= 1:
        raise ValueError("CP requires a coupling coefficient in (0, 1]")
    if c < 0.01:
        maximum = 0.5 * (c + 0.25 * c**3)
    else:
        maximum = (1 - math.sqrt(1 - c * c)) / c
    rho = maximum * square.conjugate() / magnitude
    yl = ((1 - rho) / (1 + rho) + 1) * y22.real - y22
    zl = 1 / yl
    zin = 1 / (y11 - square / (y22 + yl))
    if not cmath.isfinite(zl) or not cmath.isfinite(zin):
        raise ArithmeticError("nonfinite CP impedance")
    db = -999.99 if maximum < 1e-20 else 10 * math.log10(maximum)
    return Coupling(first, second, db, zl, zin, c)


def compute(segments, admittances) -> tuple[Coupling, ...]:
    """Compute all declared CP pairs in order, once the drives are complete.

    Rows of the square matrix correspond to separate single-source drives.
    Each column contains a target's physical wire current in A divided by
    that row's complex source voltage in V. Both axes use CP order.
    """
    targets = tuple(tuple(s) for s in segments)
    n = len(targets)
    for segment in targets:
        if len(segment) != 3 or not all(isinstance(i, (int, np.integer)) for i in segment):
            raise ValueError("expected CP tag, ordinal and absolute segment")
        if min(segment[1:]) < 1:
            raise ValueError("CP segment numbers are one-based")
    if not 2 <= n <= 5 or len({s[2] for s in targets}) != n:
        raise ValueError("CP requires two to five distinct segments")
    y = np.asarray(admittances, dtype=np.complex128)
    if y.shape != (n, n) or not np.isfinite(y).all():
        raise ValueError("expected one finite CP admittance per drive and target")
    rows = []
    for i, j in combinations(range(n), 2):
        mutual = 0.5 * (complex(y[i, j]) + complex(y[j, i]))
        try:
            rows.append(_pair(targets[i], targets[j], complex(y[i, i]), mutual, complex(y[j, j])))
        except ZeroDivisionError as exc:
            raise ArithmeticError(f"singular CP pair {targets[i]}, {targets[j]}") from exc
    return tuple(rows)


class CouplingSweep:
    """Retain only the small admittance table across the drives of a CP group."""

    def __init__(self):
        self._group = self._matrix = None
        self._rows = []

    def add(self, event, solution, matrix_key, *, target_currents=None) -> tuple[Coupling, ...]:
        """Sample an ordered single drive. Observations of old currents never count.

        An optional vector of complex terminal currents in CP order lets a
        formulation retain its own work measure independently of wire samples.
        """
        targets = event.coupling
        if not targets:
            return ()
        group = event.job, event.coupling_line
        if self._group != group:
            self._group = group
            self._matrix = None
            self._rows.clear()
        if len(self._rows) == len(targets):
            raise ValueError("a new CP group is required after a completed sequence")
        if len(solution.ports) != 1 or solution.ports[0].segment != targets[len(self._rows)][2]:
            return ()
        if self._rows and self._matrix != matrix_key:
            raise ValueError("structure changed between CP drives")
        self._matrix = matrix_key
        if target_currents is None:
            target_currents = solution.currents[[s[2] - 1 for s in targets]]
        if target_currents.shape != (len(targets),) or not np.isfinite(target_currents).all():
            raise ValueError("expected one finite current per CP target")
        self._rows.append(target_currents / solution.ports[0].voltage)
        return compute(targets, self._rows) if len(self._rows) == len(targets) else ()
