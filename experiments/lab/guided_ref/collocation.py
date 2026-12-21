"""Guided modes from fictitious longitudinal line sources in physical coordinates."""

from dataclasses import dataclass
from math import pi
from typing import NamedTuple

import numpy as np
from scipy import optimize, special

A, B, K = 0.12, 0.24, 0.15
CENTERS = (-0.5, 0.5)
MATERIALS = {
    "equal": (2.3, 2.3),
    "unequal": (2.3, 4.0),
    "lossy": (2.3 - 0.04j, 4 - 0.16j),
}


class Field(NamedTuple):
    """Magnetic fields scaled by eta0. Transverse fields omit a factor -j/k0."""

    ez: np.ndarray
    hz: np.ndarray
    er: np.ndarray
    et: np.ndarray
    hr: np.ndarray
    ht: np.ndarray

    def apply(self, coefficients):
        return Field(*(x @ coefficients for x in self))


class Samples:
    """Map line-source coefficients to axial and transverse field components."""

    def __init__(self, sources, targets, angle):
        # Positive source points and their mirror images in the plane y=0.
        offset = targets[:, None] - np.r_[sources, sources.conj()]
        local = offset * np.exp(-1j * angle[:, None])
        self.r = np.abs(local)
        self.normal = local.real / self.r
        self.tangent = local.imag / self.r

    def fields(self, p, eps):
        delta = eps - p * p
        if eps == 1:
            decay = K * np.sqrt(-delta)
            if decay.real <= 0:
                raise ValueError("non-decaying exterior")
            x = self.r * decay
            if np.iscomplexobj(x):
                value, derivative = special.kv(0, x), -decay * special.kv(1, x)
            else:
                value, derivative = special.k0(x), -decay * special.k1(x)
        else:
            wave = K * np.sqrt(delta)
            x = self.r * wave
            if np.iscomplexobj(x):
                value, derivative = special.yv(0, x), -wave * special.yv(1, x)
            else:
                value, derivative = special.y0(x), -wave * special.y1(x)

        def parity(points):
            first, mirror = np.hsplit(points, 2)
            return first + mirror, first - mirror

        e, h = parity(value)
        en, hn = parity(self.normal * derivative)
        et, ht = parity(self.tangent * derivative)
        zero = np.zeros_like(e)
        return Field(
            np.hstack((e, zero)),
            np.hstack((zero, h)),
            np.hstack((p * en, ht)) / delta,
            np.hstack((p * et, -hn)) / delta,
            np.hstack((-eps * et, p * hn)) / delta,
            np.hstack((eps * en, p * ht)) / delta,
        )


@dataclass(frozen=True)
class Mode:
    p: complex
    coefficients: np.ndarray
    currents: np.ndarray
    singular_ratio: float
    reciprocal_error: float
    condition: float


class Pair:
    def __init__(self, count, factor, materials):
        self.count = count
        self.materials = materials
        theta = (np.arange(count) + 0.5) * pi / count
        ray = np.exp(1j * theta)
        self.air = np.concatenate([c + B * factor * ray for c in CENTERS])
        self.coats = [c + np.r_[A * factor * ray, B / factor * ray] for c in CENTERS]
        self.points = self.boundaries(theta)

    def boundaries(self, theta):
        ray = np.exp(1j * theta)
        return [
            (
                Samples(coat, c + A * ray, theta),
                Samples(coat, c + B * ray, theta),
                Samples(self.air, c + B * ray, theta),
            )
            for c, coat in zip(CENTERS, self.coats)
        ]

    def system(self, p):
        """Two impressed E_z amplitudes drive independent unit circumferential currents."""
        n = self.count
        m = 4 * n
        size = 3 * m + 2
        system = np.zeros((size, size), dtype=np.result_type(p, *self.materials))
        loads = np.zeros((size, 2), dtype=system.dtype)
        loads[-2:] = np.eye(2)
        for i, (eps, (core, inside, outside)) in enumerate(zip(self.materials, self.points)):
            metal = core.fields(p, eps)
            coat = inside.fields(p, eps)
            air = outside.fields(p, 1)
            columns = slice((i + 1) * m, (i + 2) * m)
            r = 6 * n * i
            system[r : r + n, columns] = metal.ez
            system[r : r + n, -2 + i] = -1
            system[r + n : r + 2 * n, columns] = A * metal.et
            for j, key in enumerate(("ez", "hz", "et", "ht"), 2):
                rows = slice(r + j * n, r + (j + 1) * n)
                scale = 1 if j < 4 else B * (p * p - 1)
                system[rows, columns] = scale * getattr(coat, key)
                system[rows, :m] = -scale * getattr(air, key)
            system[-2 + i, columns] = A * metal.ht.mean(axis=0)
        return system, loads

    def determinant(self, p):
        return np.linalg.det(np.linalg.solve(*self.system(p))[-2:])

    def mode(self, p):
        matrix, loads = self.system(p)
        response = np.linalg.solve(matrix, loads)
        z = response[-2:]
        _, s, vh = np.linalg.svd(z)
        current = vh[-1].conj()
        current = current / current[0]
        coeff = response[:-2] @ current
        return Mode(
            p,
            coeff.reshape(3, -1),
            current,
            s[-1] / s[0],
            np.linalg.norm(z - z.T) / s[0],
            np.linalg.cond(matrix),
        )

    def roots(self):
        """Bracket positive real roots below the smaller jacket wavenumber."""
        grid = 1 + np.geomspace(5e-4, 0.48, 20)
        determinant = [self.determinant(p) for p in grid]
        modes = {}
        for left, right, f, g in zip(grid, grid[1:], determinant, determinant[1:]):
            if f * g >= 0:
                continue
            p = optimize.brentq(self.determinant, left, right, xtol=1e-14)
            mode = self.mode(p)
            key = "differential" if mode.currents[1] < 0 else "common"
            if key in modes or mode.singular_ratio > 1e-7:
                raise ArithmeticError("ambiguous real mode")
            modes[key] = mode
        if len(modes) != 2:
            raise ArithmeticError("missing principal mode")
        return modes

    def lossy(self, start):
        def objective(x):
            y = self.determinant(complex(*x))
            return y.real, y.imag

        solution = optimize.root(objective, [start.real, start.imag], tol=1e-11)
        mode = self.mode(complex(*solution.x))
        if mode.singular_ratio > 1e-7 or mode.p.imag >= 0 or mode.currents[1].real >= 0:
            raise ArithmeticError("lossy continuation failed")
        return mode

    def diagnostics(self, mode):
        # Independent angular grid, with no collocation points.
        count = 4 * self.count + 7
        theta = (np.arange(count) + 0.37) * 2 * pi / count
        axial = transverse = normal = scale_z = scale_t = 0.0
        current = []

        def peak(*vectors):
            return max(abs(v).max() for v in vectors)

        c = mode.coefficients
        for i, (eps, (core, inside, outside)) in enumerate(
            zip(self.materials, self.boundaries(theta))
        ):
            metal = core.fields(mode.p, eps).apply(c[i + 1])
            coat = inside.fields(mode.p, eps).apply(c[i + 1])
            air = outside.fields(mode.p, 1).apply(c[0])
            scale_z = max(scale_z, peak(coat.ez, coat.hz, air.ez, air.hz))
            scale_t = max(scale_t, peak(metal.ht, coat.et, coat.ht, air.et, air.ht))
            axial = max(axial, peak(metal.ez, coat.ez - air.ez, coat.hz - air.hz))
            transverse = max(transverse, peak(metal.et, coat.et - air.et, coat.ht - air.ht))
            normal = max(normal, peak(metal.hr, eps * coat.er - air.er, coat.hr - air.hr))
            current.append(A * metal.ht.mean())

        ratio = current[1] / current[0]
        return dict(
            p=mode.p,
            ratio=ratio,
            axial=axial / scale_z,
            transverse=transverse / scale_t,
            normal=normal / scale_t,
            current_error=abs(ratio / mode.currents[1] - 1),
            mode_error=mode.singular_ratio,
            reciprocal_error=mode.reciprocal_error,
            condition=mode.condition,
        )
