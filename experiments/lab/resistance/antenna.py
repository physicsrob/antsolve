"""Distributed finite-conductivity boundary on the full Maxwell meridian solve."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy import sparse, special

from experiments.physics.jacket.maxwell import (
    ETA,
    HALF,
    LENGTH,
    METAL,
    OUTER,
    WAVE,
    _axis,
    _combine,
    _graded,
)


def _tail(x, small, coarse, growth, scale):
    edges = [x]
    h = small
    start = x + 0.45 * WAVE
    while edges[-1] + h < start:
        edges.append(edges[-1] + h)
        h = min(growth * h, coarse)
    if start - edges[-1] < 0.3 * h:
        edges.pop()
    return np.r_[edges, start + np.linspace(0.0, 0.55 * WAVE, int(9 * scale) + 1)]


def _sample(index, size):
    return sparse.coo_matrix(
        (np.ones(len(index)), (np.arange(len(index)), index)), shape=(len(index), size)
    ).tocsr()


@dataclass
class Result:
    y: complex
    watts: float
    radiation: float
    jacket: float
    barrel: float
    ends: float
    length: complex
    tip_length: complex
    rms_length: float
    tip_rms: float
    profile: np.ndarray | None

    @property
    def residual(self):
        return (self.watts - self.radiation - self.jacket - self.barrel - self.ends) / self.watts


class Antenna:
    """Q = 2 pi r H_phi in metres with a fixed 2 mm voltage span at z=0."""

    def __init__(self, solid, degree=2, scale=1):
        small, coarse, growth = 12e-6 / scale**2, WAVE / (10 * scale), 1 + 1.5 / scale

        def axis(hi, mid):
            return np.r_[
                _graded(0.0, mid, small, coarse, growth)[:-1],
                _graded(mid, hi, small, coarse, growth)[:-1],
                _tail(hi, small, coarse, growth, scale),
            ]

        re = axis(OUTER, METAL)
        ze = axis(HALF, 0.001)
        r, radial = _axis(re, degree, OUTER + 0.45 * WAVE, 0.55 * WAVE, 1.2 * WAVE)
        z, axial = _axis(ze, degree, HALF + 0.45 * WAVE, 0.55 * WAVE, 1.2 * WAVE)
        cut, tip = np.searchsorted(r, METAL), np.searchsorted(z, HALF)
        assert r[cut] == METAL and z[tip] == HALF
        inner = np.arange(len(r) * len(z)).reshape(len(r), len(z))
        outer = inner.copy()
        size = inner.size
        if not solid:
            # The open tube has two distinct field traces until the tip.
            outer[cut, :tip] = size + np.arange(tip)
            size += tip
        free = np.ones(size, dtype=bool)
        free[inner[0]] = False
        if solid:
            free[inner[:cut, :tip]] = False

        def scatter(local, labels):
            a = local.tocoo()
            idx = labels.ravel()
            total = sparse.coo_matrix((a.data, (idx[a.row], idx[a.col])), shape=(size, size))
            return total.tocsr()[free, :][:, free]

        inside = re[1:] <= METAL
        above = ze[:-1] >= HALF
        all_z = np.ones(len(ze) - 1, dtype=bool)
        self.stiffness = self.mass = self.flux = 0
        for rings, heights, labels in (
            (~inside, all_z, outer),
            (inside, above if solid else all_z, inner),
        ):
            kr, mr = radial(rings, radial=True)
            kz, mz = axial(heights)
            self.stiffness += scatter(_combine(kr, mr, kz, mz), labels)
            self.mass += scatter(sparse.kron(mr, mz, format="csr"), labels)
            flux = _combine(*radial(rings, radial=True, flux=True), *axial(heights, flux=True))
            self.flux += scatter(flux, labels)
        material = (~inside) & (re[1:] <= OUTER)
        self.jacket = scatter(_combine(*radial(material, radial=True), *axial(~above)), outer)
        # The rod carries current on the outside and across the end disk.
        # The sheet carries the difference between its two traces.
        trace = _sample(outer[cut], size)
        if not solid:
            trace -= _sample(inner[cut], size)
        trace = trace[:, free]
        self.trace = trace
        self.degree = degree
        self.sides = ze[ze <= HALF]
        self.barrel = trace.T @ axial(~above)[1].real @ trace
        disk = _sample(inner[:, tip], size)[:, free]
        self.ends = METAL * (disk.T @ radial(inside, radial=True)[1].real @ disk)
        if not solid:
            self.ends *= 0.0
        weights = axial(ze[1:] <= 0.001)[1].sum(axis=1).A1.real / 0.002
        self.drive = trace.T @ weights

    def _profile(self, current):
        """Sample axial current and independently integrate square and modulus."""
        degree = self.degree
        edges = self.sides
        width = np.diff(edges)
        nodes = np.arange(degree + 1) / degree
        cells = np.arange(degree + 1) + degree * np.arange(len(width))[:, None]

        def shape(t):
            terms = []
            for i, node in enumerate(nodes):
                other = np.delete(nodes, i)
                terms.append(np.prod((t[..., None] - other) / (node - other), axis=-1))
            return np.stack(terms, axis=-1)

        x, w = special.roots_legendre(degree + 1)
        sampled = current[cells] @ shape((x + 1) / 2).T
        reaction = width @ (sampled**2 @ w)
        heating = width @ (abs(sampled) ** 2 @ w)
        z = HALF * np.linspace(0, 1, 9)
        i = np.maximum(0, np.searchsorted(edges, z) - 1)
        t = (z - edges[i]) / width[i]
        return np.sum(current[cells[i]] * shape(t), axis=1), reaction, heating

    def solve(self, x, eps=2.3, surface=0.0, cap=0.0, *, sample=False):
        k = 2 * pi * x / LENGTH
        f = 2j * pi * k / ETA
        barrel, end = surface / (2 * pi * METAL), cap / (2 * pi * METAL)
        system = self.stiffness - k * k * self.mass + (1 / eps - 1) * self.jacket
        system += f * (barrel * self.barrel + end * self.ends)
        q = sparse.linalg.spsolve(system.tocsc(), f * self.drive, permc_spec="MMD_AT_PLUS_A")
        y = 2 * self.drive @ q
        i, t = self.barrel @ q, self.ends @ q
        profile = None
        if sample:
            profile, reaction, heating = self._profile(self.trace @ q / y)
            if (
                abs(reaction - 2 * (q @ i) / y**2) > 1e-12
                or abs(heating - 2 * np.vdot(q, i).real / abs(y) ** 2) > 1e-12
            ):
                raise ArithmeticError("independent current integration failed")
        return Result(
            y,
            y.real / 2,
            (np.vdot(q, self.flux @ q) / f).real,
            (1 / eps).imag * np.vdot(q, self.jacket @ q).real / f.imag,
            barrel.real * np.vdot(q, i).real,
            end.real * np.vdot(q, t).real,
            2 * (q @ i) / y**2,
            2 * (q @ t) / y**2,
            2 * np.vdot(q, i).real / abs(y) ** 2,
            2 * np.vdot(q, t).real / abs(y) ** 2,
            profile,
        )
