"""7.2 MHz symmetry-reduced antenna. No measured responses enter the solve."""

from dataclasses import dataclass, replace

import numpy as np
from scipy import special

from .axial import ETA, K, Path, crossing, horizontal
from .section import Section, correction

FOOT = 0.3048


@dataclass(frozen=True)
class Fixture:
    sleeve_m: float = 0.0005
    jacket: complex = 2.3
    lift_m: float = 0.0
    ground: tuple = (30, 0.015)
    hub_m: float = 0.05
    drive_m: float = 0.1
    vertical_m: float = 33.5 * FOOT
    radial_m: float = 33 * FOOT
    tube_m: float = 0.0127
    core_m: float = 0.000512
    copper: bool = False

    def __post_init__(self):
        values = (
            self.sleeve_m,
            self.jacket,
            self.lift_m,
            *self.ground,
            self.hub_m,
            self.drive_m,
            self.vertical_m,
            self.radial_m,
            self.tube_m,
            self.core_m,
        )
        if not np.isfinite(values).all() or self.lift_m < 0 or self.sleeve_m <= 0:
            raise ValueError("finite positive sleeve and nonnegative clearance required")
        if not (
            0 < self.tube_m < self.drive_m < self.vertical_m
            and 0 < max(self.core_m, self.tube_m) < self.hub_m < self.radial_m
        ):
            raise ValueError("unresolved feed or radial geometry")
        if not (1.15 <= self.section.ratio <= 3 and self.core_m >= 0.0005):
            raise ValueError("jacket geometry outside study range")
        if self.ground[1] == 0 and self.ground[0] != 1:
            raise ValueError("use lossy soil or a matched-air control")

    @property
    def height(self):
        return self.core_m + self.sleeve_m + self.lift_m

    @property
    def section(self):
        er, sigma = self.ground
        soil = er - 1j * (59.96 * 299.8 / 7.2) * sigma
        return Section(
            (self.core_m + self.sleeve_m) / self.core_m,
            self.height / self.core_m,
            self.jacket,
            soil,
        )


@dataclass(frozen=True)
class Grid:
    panels: int = 64
    order: int = 6
    angular: int = 32
    transform: int = 10
    fine: bool = False
    isolated: bool = False


def _edges(start, length, panels, *, ratio, tip):
    width = (length - start) / panels
    growth = [start]
    while (ratio - 1) * growth[-1] < width and ratio * growth[-1] < length - width:
        growth.append(growth[-1] * ratio)
    n = int(np.ceil((length - growth[-1]) / width))
    run = np.linspace(growth[-1], length, n + 1)
    end = length - (length - run[-2]) * 2.0 ** -np.arange(1, tip + 1)
    return np.r_[growth[:-1], run[:-1], end, length]


def _paths(fixture, grid):
    n = grid.panels
    if n < 8 or grid.order < 3:
        raise ValueError("use at least eight panels and third-order axial integration")
    z = _edges(fixture.drive_m, fixture.vertical_m, n, ratio=1.7, tip=3)
    feed = np.linspace(0, fixture.drive_m, max(2, n // 16) + 1)
    r = _edges(fixture.hub_m, fixture.radial_m, n, ratio=1.3, tip=6)
    return Path(np.r_[feed[:-1], z], grid.order), Path(np.r_[0, r], grid.order)


def _impedance(test, source, parts):
    vector, scalar = parts
    return (1j * K * vector + (test.slope.T @ scalar @ source.slope) / (1j * K)) * ETA / (4 * np.pi)


@dataclass
class Solution:
    z: complex
    current_v: np.ndarray
    current_r: np.ndarray
    vertical: Path
    radial: Path
    count: int
    fixture: Fixture
    residual: float
    min_work: float
    max_work: float
    min_charge: float
    isolated: bool

    @property
    def accepted(self):
        return (1 / self.z).real / 2

    def propagating(self, order=16):
        """Watts to sky and through the plane in modes propagating in air."""
        soil = self.fixture.section.soil
        t, w = special.roots_legendre(order)
        start = np.array([0, 0.025, 0.1, 0.3, 1])
        step = np.diff(start)[:, None] / 2
        mu = (start[:-1, None] + (1 + t) * step).ravel()
        weights = (w * step).ravel()
        u = np.sqrt(1 - mu**2)
        v = np.sqrt(soil - u**2)
        rs = (mu - v) / (mu + v)
        rp = (soil * mu - v) / (soil * mu + v)
        phase = np.exp(1j * K * mu * self.fixture.height)
        vphase = np.exp(1j * K * mu[:, None] * self.vertical.samples)
        vz = self.vertical.current @ self.current_v
        up = phase * (vphase @ vz)
        down = (vphase.conj() @ vz) / phase
        phi = np.pi / self.count * (np.arange(order) + 0.5) / order
        hr = self.radial.current @ self.current_r
        # Polynomial Fourier expansion on the short propagating interval.
        freq = 1j * K * self.radial.samples
        powers = np.arange(28)
        moment = ((freq[:, None] ** powers) / special.factorial(powers)).T @ hr
        te = np.zeros((len(mu), order), complex)
        tm = np.zeros_like(te)
        for angle in 2 * np.pi * np.arange(self.count) / self.count:
            cosine = np.cos(angle - phi)
            h = np.polynomial.polynomial.polyval(u[:, None] * cosine, moment)
            te += np.sin(angle - phi) * h
            tm += cosine * h
        upper = -u[:, None] * up[:, None] + (mu * phase)[:, None] * tm
        lower = -u[:, None] * down[:, None] - (mu / phase)[:, None] * tm
        sky = abs(te * (phase + rs / phase)[:, None]) ** 2 + abs(upper + rp[:, None] * lower) ** 2
        ground = (1 - abs(rs) ** 2)[:, None] * abs(te) ** 2
        ground += (1 - abs(rp) ** 2)[:, None] * abs(lower) ** 2
        return ETA * K**2 / (16 * np.pi) * (np.array([sky, ground]).mean(axis=2) @ weights)


def solve(fixture=Fixture(), grid=Grid(), count=4):
    """All radials have equal current. count must be even."""
    if count < 2 or count % 2:
        raise ValueError("an even radial count is required")
    if fixture.hub_m * np.sin(np.pi / count) <= fixture.core_m + fixture.sleeve_m:
        raise ValueError("overlapping insulated wires at the hub")
    vertical, radial = _paths(fixture, grid)
    inputs = (fixture.height, fixture.section.soil)
    v = vertical.own(fixture.tube_m, *inputs, vertical=True, fine=grid.fine)
    h = radial.own(fixture.core_m, *inputs, vertical=False, fine=grid.fine)
    cross = crossing(vertical, radial, *inputs, fixture.tube_m, fine=grid.fine)
    pair = horizontal(radial, *inputs, fine=grid.fine)
    vector, scalar = h
    section = fixture.section
    if grid.isolated:
        # Distant-plane control. Retain the line image and apply
        # the isolated annulus correction to the free ring only.
        section = replace(section, soil=1)
    scalar[1:, 1:] += correction(
        section, radial.edges[1:], fixture.core_m, order=grid.angular, rule=grid.transform
    )
    for j in range(1, count // 2 + 1):
        pv, ps = pair(np.cos(2 * np.pi * j / count))
        multiplicity = 1 if j == count // 2 else 2
        vector += multiplicity * pv
        scalar += multiplicity * ps
    h = vector / count, scalar / count
    vv = _impedance(vertical, vertical, v)
    rr = _impedance(radial, radial, h)
    vr = _impedance(vertical, radial, cross)
    if fixture.copper:
        # Isolated solid round conductor. The ideal hub stays lossless.
        sigma = 58e6
        decay = np.sqrt(1j * K * ETA * sigma)
        x = decay * fixture.core_m
        internal = (
            decay * special.ive(0, x) / (special.ive(1, x) * 2 * np.pi * sigma * fixture.core_m)
        )
        weights = np.diff(radial.edges) * internal / (6 * count)
        weights[0] = 0
        rr += np.diag(weights, 1) + np.diag(weights, -1)
        rr += 2 * np.diag(np.r_[weights, 0] + np.r_[0, weights])
    # Inward sum of radial currents is the vertical current at the hub.
    # Each radial's first cell is a short ideal bridge of constant current.
    nv, nr = len(vv), len(rr)
    restrict = np.eye(nv + nr)[:, np.r_[0 : nv - 1, nv + 2 : nv + nr - 1]]
    restrict[nv : nv + 2, 0] = 1
    matrix = restrict.T @ np.block([[vv, -vr], [-vr.T, rr]]) @ restrict
    rhs = np.zeros(len(matrix))
    stop = np.searchsorted(vertical.edges, fixture.drive_m)
    width = np.diff(vertical.edges[: stop + 1]) / (2 * fixture.drive_m)
    rhs[:stop] += width
    rhs[1 : stop + 1] += width
    solution = np.linalg.solve(matrix, rhs)
    residual = np.max(abs(matrix @ solution - rhs)) / np.max(rhs)
    current = restrict @ solution
    energy = np.block([[v[1], cross[1][:, 1:]], [cross[1][:, 1:].T, h[1][1:, 1:]]])
    work = np.linalg.eigvalsh((matrix.real + matrix.real.T) / 2)
    return Solution(
        1 / (rhs @ solution),
        current[:nv],
        -current[nv:] / count,
        vertical,
        radial,
        count,
        fixture,
        residual,
        work[0],
        work[-1],
        np.linalg.eigvalsh(energy.real)[0],
        grid.isolated,
    )
