"""Deferred accuracy checks, independent of the NEC-2 conformance suite.

All cases describe existing public examples or explicit controls on them.
The PyNEC adapter is optional. Reading and scoring saved data needs only Python.
"""

from dataclasses import dataclass
from math import acosh, isfinite, pi, tan

# The nominal 1 m wavelength and finite-difference frequency from Burke §2.1.
# Keep these fixed in physical units across solvers. See README for the small
# difference with the effective wavelength of the PyNEC build in this study.
F_MHZ = 299.8
DIAMETER_M = 0.002
LINE_LENGTH_M = 10.0
LINE_STEPS_PPM = (1000, 500, 250)
LINE_MESH = (101, 201, 401)
SPACINGS = (1.1, 2, 5, 10)
FEED_RATIOS = (0.1, 0.25, 0.5, 1, 2, 4, 10)
LOOP_MESH = (22, 44, 88)
LOOP_SIZES = (0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0002, 0.0001, 0.00001)

# W4RNL, Antenna Modeling Notes 82. Positive outer edge of each piece
# from the center, diameter (both in inches), number of segments. The first
# piece spans the center. Vary the loss separately from the radius changes.
TAPERS = {
    "low": ((72, 1, 13), (120, 0.875, 4), (156, 0.75, 3), (205.95, 0.625, 4)),
    "high": ((4, 3.419, 1), (48, 0.875, 5), (96, 0.75, 6), (138, 0.625, 6), (203.5, 0.5, 8)),
}


@dataclass(frozen=True)
class Trial:
    family: str
    mesh: int
    ratio: float
    variant: str
    ppm: int = 0

    @property
    def name(self):
        return f"{self.family}_{self.mesh}_{self.ratio:g}_{self.variant}_{self.ppm}"

    @property
    def mhz(self):
        if self.family == "taper":
            return 14.175
        if self.family == "loop":
            return F_MHZ * self.ratio
        return F_MHZ * (1 + self.ppm * 1e-6)

    @property
    def segments(self):
        if self.family == "line":
            return 2 * self.mesh
        if self.family == "feed":
            return 2 * self.mesh + int(self.variant)
        if self.family == "taper":
            pieces = TAPERS[self.variant.split("_")[0]]
            return self.mesh * (pieces[0][2] + 2 * sum(p[2] for p in pieces[1:]))
        return self.mesh

    @property
    def needs_gain(self):
        return self.family in ("feed", "taper")


def trials():
    for n in LINE_MESH:
        for spacing in SPACINGS:
            for kernel in ("thin", "ek"):
                for step in LINE_STEPS_PPM:
                    for sign in (-1, 1):
                        yield Trial("line", n, spacing, kernel, sign * step)
    for n in (25, 50, 100):
        for ratio in FEED_RATIOS:
            for center in ("1", "3"):
                yield Trial("feed", n, ratio, center)
    for n in LOOP_MESH:
        for size in LOOP_SIZES:
            yield Trial("loop", n, size, "pec")
    for name in TAPERS:
        for scale in (1, 3):
            for loss in ("al", "pec"):
                for kernel in ("thin", "ek"):
                    yield Trial("taper", scale, 1, f"{name}_{loss}_{kernel}")


def ideal_line_ohm(spacing_diameters):
    """Differential TEM impedance for parallel, round PEC wires in air."""
    if not isfinite(spacing_diameters) or spacing_diameters <= 1:
        raise ValueError("Conductors must be separate")
    return 120 * acosh(spacing_diameters)  # eta_0 ≈ 120 pi ohm


def line_from_ports(z_plus, z_minus):
    """One open half-line sees half of the +/-1 V differential drive.

    The two active impedances are V_i / I_i. Hence the admittances add
    for the differential excitation, and subtract for common mode.
    """
    if not z_plus or not z_minus:
        raise ValueError("Zero port impedance")
    y1, y2 = 1 / z_plus, 1 / z_minus
    if not y1 + y2:
        raise ValueError("Zero differential current")
    return 0.5 * (y1 + y2), abs((y1 - y2) / (y1 + y2))


def line_from_slope(y_low, y_high, step_ppm):
    """Burke §2.1, symmetric difference about five wavelengths per open half."""
    if step_ppm <= 0 or not isfinite(step_ppm):
        raise ValueError("Positive frequency step required")
    slope = (y_high - y_low).imag / (2 * step_ppm * 1e-6)
    if slope <= 0 or not isfinite(slope):
        raise ValueError("Expected positive susceptance slope at the open-line null")
    return 10 * pi / slope


def small_loop_ohm(n, perimeter_wavelengths):
    """Leading magnetic dipole term 320 pi^4 (area / wavelength²)^2.

    The polygon has a fixed perimeter. Adjusting its area avoids attributing a
    difference from a smooth circle to the solver. Uniform current is assumed.
    """
    if n < 3 or not isfinite(perimeter_wavelengths) or perimeter_wavelengths <= 0:
        raise ValueError("Invalid polygon or electrical length")
    area = perimeter_wavelengths**2 / (4 * n * tan(pi / n))
    return 320 * pi**4 * area**2
