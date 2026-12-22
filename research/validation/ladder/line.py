"""Independent centreline EFIE for the 7.1 MHz installation. No Antsolve kernels."""

from dataclasses import dataclass
from math import ceil, pi

import numpy as np
from scipy.special import ive, roots_legendre

from experiments.assembly.wirecheck.mast import K
from experiments.assembly.wirecheck.tables import ETA
from .cuts import A, B, COPPER, FREQUENCY, GAP, JACKET, Z


def gauss(q):
    x, w = roots_legendre(q)
    return (x + 1) / 2, w / 2


@dataclass
class Wire:
    nodes: np.ndarray
    sections: np.ndarray

    def __post_init__(self):
        self.vector = np.diff(self.nodes, axis=0)
        self.length = np.linalg.norm(self.vector, axis=1)
        self.unit = self.vector / self.length[:, None]
        self.med = (self.nodes[1:] + self.nodes[:-1]) / 2

    @property
    def n(self):
        return len(self.length) - 1

    def drive(self, short=False):
        selected = self.sections == 4
        if short:
            selected &= abs(self.med[:, 1]) < 0.010
        weights = np.where(selected, self.length, 0)
        expected = 0.020 if short else 0.040
        if not np.isclose(weights.sum(), expected, atol=1e-12, rtol=0):
            raise ValueError("wrong drive length")
        return (weights[:-1] + weights[1:]) / (2 * weights.sum())

    def pair(self, current):
        """Linear interpolation on each line. Reverse current on the descending leg."""
        for index, sign in ((6, 1), (2, -1)):
            lo, hi = np.where(self.sections == index)[0][[0, -1]]
            nodes = np.arange(lo, hi + 2)[::sign]
            yield sign * np.interp(Z, self.nodes[nodes, 2], current[nodes - 1])


def wire(exchange=0, *, level=1):
    """Nine path sections. Match tangent points and quarter turns by chords."""
    sections = []
    nodes = [np.array([-10 + exchange, -GAP / 2, 15.0])]
    ncorner = 3 * level

    def add(points, section):
        sections.extend([section] * len(points))
        nodes.extend(points)

    def straight(end, section):
        # Split at both ends geometrically and grade into the middle.
        start = nodes[-1]
        length = np.linalg.norm(end - start)
        pitch = 0.40 / level
        offsets = pitch / 2 ** np.arange(6, 0, -1)
        central = np.linspace(offsets[-1], length - offsets[-1], ceil(length / pitch))
        cuts = np.r_[offsets[:-1], central, length - offsets[-2::-1], length]
        add(start + np.outer(cuts / length, end - start), section)

    def arc(r, tangent, target, section):
        theta = np.arange(1, ncorner + 1) * pi / (2 * ncorner)
        points = nodes[-1] + r * (
            np.outer(np.sin(theta), tangent) + np.outer(1 - np.cos(theta), target)
        )
        add(points, section)

    x, y, z = np.eye(3)
    straight(np.array([-0.010, -GAP / 2, 15]), 0)
    arc(0.010, x, -z, 1)
    straight(np.array([0, -GAP / 2, 1.005]), 2)
    arc(0.005, -z, y, 3)
    add(np.linspace(nodes[-1], [0, 0.020, 1], 4 * level + 1)[1:], 4)
    arc(0.005, y, z, 5)
    straight(np.array([0, GAP / 2, 14.990]), 6)
    arc(0.010, z, x, 7)
    straight(np.array([10 + exchange, GAP / 2, 15]), 8)
    return Wire(np.array(nodes), np.array(sections))


def skin():
    """Internal impedance per metre of an isolated circular copper conductor."""
    sigma = COPPER
    gamma = np.sqrt(1j * 2 * pi * FREQUENCY * 4e-7 * pi * sigma)
    return gamma * ive(0, gamma * A) / (2 * pi * A * sigma * ive(1, gamma * A))


def static(w, i, j, t, weight):
    """Test exact straight-source Coulomb integrals on target samples t in [0,1]."""
    delta = w.nodes[i] - w.nodes[j]
    li, lj = w.length[i, None], w.length[j, None]
    a = delta[:, None, :] + w.vector[i, None, :] * t[None, :, None]
    b = a - w.vector[j, None, :]

    def squared(v):
        return np.einsum("ijk,ijk->ij", v, v)

    da2, db2 = squared(a), squared(b)
    distance = np.sqrt(da2 + A * A) + np.sqrt(db2 + A * A)
    outer = np.sqrt(da2 + B * B) + np.sqrt(db2 + B * B)
    # Integral of 1/R, then of s/(L R), where s runs from 0 to source length L.
    f = np.log1p(2 * lj / (distance - lj))
    g = np.log1p(2 * lj / (outer - lj))
    u = np.einsum("ijk,ik->ij", a, w.unit[j])
    last = (lj - 2 * u) / distance + u / lj * f
    hats = np.stack([1 - t, t], axis=1)
    scalar = np.column_stack([f @ weight, (g - f) @ weight]) / lj
    vector = np.stack(
        [(f - last) @ (weight[:, None] * hats), last @ (weight[:, None] * hats)], axis=2
    )
    return scalar, vector * li[:, :, None]


def dynamic(w, i, j, t, weight):
    """Remainder (exp(−jkR)−1)/R with its continuous value at coincident points."""
    delta = w.nodes[i] - w.nodes[j]
    ds = (
        delta[:, None, None, :]
        + w.vector[i, None, None, :] * t[None, :, None, None]
        - w.vector[j, None, None, :] * t[None, None, :, None]
    )
    r = np.sqrt(np.einsum("ijkl,ijkl->ijk", ds, ds))
    x = K * r / 2
    g = -1j * K * np.exp(-1j * x) * np.sinc(x / pi)
    hats = np.stack([1 - t, t], axis=1) * weight[:, None]
    vector = (hats.T @ g @ hats) * (w.length[i] * w.length[j])[:, None, None]
    return weight @ g @ weight, vector


def free(w, order=6):
    """Return the reciprocal air, copper and insulation matrices on interior nodes."""
    n = len(w.length)
    line = np.zeros((n + 1, n + 1), complex)
    coat = np.zeros_like(line)
    t, wt = gauss(order)
    # Geometric target refinement near both endpoints for close interactions.
    inner = 0.5 / 2 ** np.arange(1, 12)
    cuts = np.r_[0, inner[::-1], 0.5, 1 - inner, 1]
    t2 = (cuts[:-1, None] + np.outer(np.diff(cuts), t)).ravel()
    wt2 = np.outer(np.diff(cuts), wt).ravel()
    sign = np.array([[1.0, -1.0], [-1.0, 1.0]])
    scale = 1j * ETA / (4 * pi * K)
    all_i, all_j = np.indices((n, n)).reshape(2, -1)
    for start in range(0, n * n, 3000):
        sl = slice(start, start + 3000)
        i, j = all_i[sl], all_j[sl]
        scalar, vector = static(w, i, j, t, wt)
        close = np.linalg.norm(w.med[i] - w.med[j], axis=1) < (w.length[i] + w.length[j])
        if close.any():
            scalar[close], vector[close] = static(w, i[close], j[close], t2, wt2)
        ds, dv = dynamic(w, i, j, t, wt)
        dot = np.einsum("ij,ij->i", w.unit[i], w.unit[j])
        for L in (0, 1):
            for R in (0, 1):
                line[i + L, j + R] += scale * (
                    K * K * dot * (vector[:, L, R] + dv[:, L, R]) - sign[L, R] * (scalar[:, 0] + ds)
                )
                coat[i + L, j + R] -= scale * sign[L, R] * scalar[:, 1] * (1 - 1 / JACKET)
    line = line[1:-1, 1:-1]
    coat = coat[1:-1, 1:-1]
    copper = np.diag((w.length[:-1] + w.length[1:]) / 3)
    copper += np.diag(w.length[1:-1] / 6, 1) + np.diag(w.length[1:-1] / 6, -1)
    return (line + line.T) / 2, skin() * copper, (coat + coat.T) / 2
