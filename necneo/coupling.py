"""NEC-2 COUPLE calculations and isolation records for voltage-driven wires."""

import cmath
from dataclasses import dataclass
from itertools import combinations
import math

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


def records(coupling):
    """Project a completed calculation after POWER BUDGET in either layout."""
    if not coupling:
        return
    yield "\n\n\n" + " " * 36 + "- - - ISOLATION DATA - - -\n"
    yield "      - - COUPLING BETWEEN - -        MAXIMUM               - - - FOR MAXIMUM COUPLING - - -"
    yield "            SEG.              SEG.   COUPLING    LOAD IMPEDANCE (2ND SEG.)       INPUT IMPEDANCE"
    yield "  TAG/SEG.   NO.    TAG/SEG.   NO.      (DB)        REAL         IMAG.         REAL         IMAG."
    for pair in coupling:
        row = "".join(
            f" {tag:4d} {ordinal:4d} {segment:5d}  "
            for tag, ordinal, segment in (pair.first, pair.second)
        )
        row += f"{pair.db:9.3f}  "
        for z in (pair.load_impedance, pair.input_impedance):
            row += f"  {z.real:12.5E} {z.imag:12.5E}"
        if len(row) != 101:
            raise ValueError("CP isolation row overflow")
        yield row
