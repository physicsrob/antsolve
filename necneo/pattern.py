"""NEC-2 far-field quantities projected from complex rE in volts."""

from dataclasses import dataclass

import numpy as np

from .kernels import NEC2
from .kernels.arrays import SnapshotRecord
from .requests import Grid


@dataclass(frozen=True)
class Pattern(SnapshotRecord):
    """Ordered angular samples. All angles in degrees and all gains in dB.

    The first and second gains are major/minor or vertical/horizontal as
    requested by the RP card. Values below the NEC-2 floor print as -999.99.
    Average power gain is dimensionless and solid angle is in steradians.
    """

    first_db: np.ndarray
    second_db: np.ndarray
    total_db: np.ndarray
    axial_ratio: np.ndarray
    tilt_deg: np.ndarray
    sense: np.ndarray
    average_gain: float | None = None
    solid_angle_sr: float | None = None
    normalization_db: float | None = None
    normalized_db: np.ndarray | None = None


def phase_deg(values):
    """CANG uses angle zero for an exact zero, including signed zeros."""
    return np.where(values == 0, 0, np.angle(values) * NEC2.degrees_per_radian)


def field_columns(values, wavelength, distance):
    """RDPAT range factor and unwrapped phasor columns for listing and PL 3."""
    magnitude, phase = abs(values), phase_deg(values)
    offset = 0.0
    if distance >= 1e-20:
        offset = -360 * ((distance / wavelength) % 1)
        magnitude /= distance
        phase += offset
    return magnitude, phase, offset


def _db(gain):
    # DB10 floors every value below its threshold, including negative gain.
    return np.where(gain >= 1e-20, 10 * np.log10(np.maximum(gain, 1e-300)), -999.99)


def _average(grid, points, gain):
    """RDPAT integrates to half-step edges using the full specified solid angle."""
    n, m = grid.counts
    dt, dp = np.asarray(grid.step) * NEC2.radians_per_degree
    start = grid.start[0] * NEC2.radians_per_degree
    stop = start + (n - 1) * dt
    extent = abs(dp * (m - 1) * (np.cos(start) - np.cos(stop)))
    if extent < 1e-15:
        raise ValueError("undefined average for a zero-area pattern")
    theta = points[:, 0] * NEC2.radians_per_degree
    it, ip = np.rint((points - grid.start) / grid.step).T
    lower = np.where(it == 0, theta, theta - dt / 2)
    upper = np.where(it == n - 1, theta, theta + dt / 2)
    weights = abs(dp * (np.cos(lower) - np.cos(upper))) * np.where(
        (ip == 0) | (ip == m - 1), 0.5, 1
    )
    return float((weights @ gain) / extent), float(extent)


def pattern(
    grid: Grid,
    points,
    values,
    accepted: float | None,
    wavelength: float,
    *,
    incident=None,
    radiated=None,
) -> Pattern:
    # RDPAT evaluates polarization and its thresholds before multiplying the
    # normalized far-field components by the wavelength for the report.
    et, ep = (values / wavelength).T
    t, p = abs(et) ** 2, abs(ep) ** 2
    null = (t <= 1e-20) & (p <= 1e-20)
    delta = phase_deg(ep) - phase_deg(et)
    delta = np.where(abs(delta) > 180, delta - np.sign(delta) * 360, delta)
    cross = 2 * abs(et) * abs(ep) * np.cos(delta * NEC2.radians_per_degree)
    diff = t - p
    tilt = np.where(null | ((cross == 0) & (diff == 0)), 0, 0.5 * np.arctan2(cross, diff))
    s = np.sin(tilt)
    projection = diff * s * s - cross * s * np.cos(tilt)
    major = np.where(null, 0, t - projection)
    minor = np.where(null, 0, np.maximum(p + projection, 0))
    axial = np.sqrt(minor / np.maximum(major, 1e-300))
    sense = np.where(
        null, "", np.where(axial <= 1e-5, "LINEAR", np.where(delta > 0, "LEFT", "RIGHT"))
    )
    if incident is None:
        if accepted is None or not np.isfinite(accepted) or accepted == 0:
            raise ValueError("gain requires finite nonzero input power")
        scale = wavelength**2 * NEC2.two_pi / (NEC2.eta * accepted)
    else:
        # RDPAT normalizes scattering by the incident polarization.
        scale = 4 * NEC2.pi / (1 + incident.axial_ratio**2)
    first, second = (t, p) if grid.vertical_horizontal else (major, minor)
    # Average power gain always uses input power. Directive gain uses
    # radiated power after conductor and network losses.
    average, area = _average(grid, points, scale * (t + p)) if grid.average else (None, None)
    if grid.directive:
        if radiated is None or not np.isfinite(radiated) or radiated == 0:
            raise ValueError("directive gain requires finite nonzero radiated power")
        scale *= accepted / radiated
    normalization = normalized = None
    if grid.normalization:
        component = (major, minor, t, p, t + p)[grid.normalization - 1]
        gain = _db(component * scale)
        normalization = (
            grid.normalization_db if abs(grid.normalization_db) > 1e-20 else float(gain.max())
        )
        normalized = gain - normalization
    return Pattern(
        _db(first * scale),
        _db(second * scale),
        _db((t + p) * scale),
        axial,
        tilt * NEC2.degrees_per_radian,
        sense,
        average,
        area,
        normalization,
        normalized,
    )
