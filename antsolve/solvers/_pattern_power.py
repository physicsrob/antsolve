"""Independent angular integration of the stored complex RP samples of a deck."""

from dataclasses import dataclass
from math import isfinite, pi

import numpy as np

from ..kernels import NEC2
from ..results import Observation, Result


@dataclass(frozen=True, slots=True)
class PatternPower:
    """Signed deck power in watts. A partial angular cut cannot supply this check.

    In free space and over a perfect conductor, residual_w is the outward
    field integral plus component losses minus input work. Over soil only
    the air side is measured. Then residual_w is None and excess_w gives
    the difference from the available power, which can go into the ground.
    """

    accepted_w: float
    dissipated_w: float
    radiated_w: float
    quadrature_change_w: float
    sky_only: bool
    intervals: tuple[int, int]
    coarse_intervals: tuple[int, int]

    @property
    def nonpositive_input(self) -> bool:
        return self.accepted_w <= 0

    @property
    def residual_w(self) -> float | None:
        return None if self.sky_only else self.radiated_w + self.dissipated_w - self.accepted_w

    @property
    def excess_w(self) -> float | None:
        return self.radiated_w + self.dissipated_w - self.accepted_w if self.sky_only else None


def _intensity(obs: Observation, upper: bool):
    grid = obs.grid
    if grid.kind != "RP" or grid.mode != 0:
        raise ValueError("select an RP 0 far-field observation")
    # RDPAT may suppress samples below the horizon. Check the stored grid
    # instead of assuming a rectangular pattern of the requested size.
    count = grid.counts[1]
    points = obs.points
    if (
        count < 8
        or len(points) < 5 * count
        or len(points) % count
        or points.shape != (len(points), 2)
        or obs.values.shape != points.shape
        or not np.isfinite(points).all()
    ):
        raise ValueError("expected a full RP grid with at least eight azimuth intervals")
    angles = points.reshape(count, -1, 2)
    theta = angles[0, :, 0]
    phi = angles[:, 0, 1]
    stop = 90 if upper else 180
    target = np.linspace(0, stop, len(theta))
    if theta[0] > theta[-1]:
        target = target[::-1]
    if not np.allclose(angles[:, :, 0], target, rtol=0, atol=1e-7):
        raise ValueError(f"the RP 0 grid must span 0 through {stop} degrees in theta")
    # A 360 degree endpoint duplicates the first meridian. Also accept a
    # half-open period, descending samples and a nonzero first azimuth.
    step = np.copysign(360.0, phi[-1] - phi[0])
    if not np.all(np.diff(phi) * np.sign(step) > 0):
        raise ValueError("RP phi angles must progress without repeated samples")
    for intervals in (count, count - 1):
        expected = (step / intervals) * np.arange(count)
        if np.allclose(angles[:, :, 1] - phi[0], expected[:, None], rtol=0, atol=1e-7):
            break
    else:
        raise ValueError("the RP 0 grid must cover exactly one full turn in phi")
    # Values are peak rE, independent of printed range, normalization,
    # directive gain, negative feed power and the listing's dB floor.
    with np.errstate(over="raise", invalid="raise"):
        flux = np.square(np.abs(obs.values)).sum(axis=1) / (2 * NEC2.eta)
    if not np.isfinite(flux).all():
        raise ValueError("nonfinite power in RP fields")
    flux = flux.reshape(count, -1)
    if count != intervals:
        flux[0] = 0.5 * flux[0] + 0.5 * flux[-1]
    return flux[:intervals, ::-1] if theta[0] > theta[-1] else flux[:intervals]


def _watts(flux, upper):
    """Periodic azimuth average and Clenshaw–Curtis integration in cos(theta)."""
    f = flux.mean(axis=0)
    # Reflect the upper hemisphere about the horizon, then take half the
    # integral. This uses no unobserved lower-hemisphere field values.
    if upper:
        f = np.concatenate((f, f[-2::-1]))
    n = len(f) - 1
    # DCT-I by even extension. Only even cosine terms survive the integral
    # of cos(k theta) sin(theta) on [0, pi], with weight 2 / (1 - k**2).
    coefficients = np.fft.rfft(np.concatenate((f, f[-2:0:-1]))).real[::2] / n
    coefficients[0] *= 0.5
    if n % 2 == 0:
        coefficients[-1] *= 0.5
    k = np.arange(0, n + 1, 2, dtype=np.float64)
    return float((pi if upper else 2 * pi) * (coefficients @ (2 / (1 - k * k))))


def _stride(n, minimum):
    # Downsample both angular coordinates on their original, uniform grids.
    for stride in (2, 3, 5, 7):
        if n % stride == 0 and n // stride >= minimum:
            return stride
    raise ValueError(
        "for a nested RP power check, use even interval counts "
        "(at least four in theta and eight in phi)"
    )


def pattern_power(result: Result, *, observation: int = 0) -> PatternPower:
    """Integrate a complete RP 0 pattern already stored on a deck Result.

    Select a zero-based observation. Use a full turn in phi, with or
    without a repeated last point. Include both theta endpoints, 0 to 180
    in free space or 0 to 90 over ground. Use even interval counts so both
    axes can be subsampled. The reported quadrature change compares the
    full integral with a coarser subset. Agreement does not exclude aliasing.
    """
    if not isinstance(result, Result):
        raise TypeError("expected a solved NEC deck Result")
    solution = result.solution
    if solution.accepted is None or result.execution.incident is not None:
        raise ValueError("a receiving calculation has no driven power budget")
    if type(observation) is not int or not 0 <= observation < len(result.observations):
        raise ValueError("select an existing RP 0 observation by zero-based index")
    ground = result.execution.model.ground
    if ground not in (-1, 0, 1, 2):
        raise ValueError("unsupported ground for the RP power integral")
    upper = ground != -1
    flux = _intensity(result.observations[observation], upper)
    nt, nphi = flux.shape[1] - 1, flux.shape[0]
    t, p = _stride(nt, 2), _stride(nphi, 4)
    fine = _watts(flux, upper)
    coarse = _watts(flux[::p, ::t], upper)
    accepted = float(solution.accepted)
    lost = float(solution.loss + solution.network_loss)
    if not all(map(isfinite, (accepted, lost, fine, coarse, fine + lost - accepted))):
        raise ArithmeticError("nonfinite deck power")
    return PatternPower(
        accepted, lost, fine, fine - coarse, ground in (0, 2), (nt, nphi), (nt // t, nphi // p)
    )
