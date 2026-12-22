"""First variation of the actual coupled operator at unit relative permittivity."""

from dataclasses import dataclass
from functools import cached_property
from time import process_time

import numpy as np
from scipy import linalg

from antsolve.solvers.joint import coupling, cube, dipole, metal, sheet, solid
from antsolve.solvers.joint.types import K_PER_HZ


HZ = 299.792458e6
K = K_PER_HZ * HZ
CENTER = (-0.075, 0.025, 0.155)
SIDE = 0.080


@dataclass(frozen=True)
class Mesh:
    around: int
    level: int
    plate: int
    block: int
    order: int = 12
    mutual: int = 6


class System:
    """Cache only unchanged blocks, leaving the wire and plate unrestricted."""

    def __init__(self, grid, base=None, log=False, *, loop_correction=False):
        # Retain the original operator for the archived air-limit study.
        # The live cross-check uses the same static identity as Antsolve.
        self.loop_correction = loop_correction
        self.grid, self.base, self.log = grid, base, log
        self.entries = {}
        self._metal = {}

    def get(self, name, fields, create):
        if name not in self.entries:
            if (
                self.base is not None
                and name in self.base.entries
                and all(getattr(self.base.grid, key) == getattr(self.grid, key) for key in fields)
            ):
                self.entries[name] = self.base.entries[name]
            else:
                start = process_time()
                self.entries[name] = create()
                if self.log:
                    print(name, "%.3f CPU seconds" % (process_time() - start), flush=True)
        return self.entries[name]

    def assemble(self):
        r = self.grid
        sections = ("level", "around")
        reflection = ("plate",)
        size = ("block",)
        order = ("order",)
        mutual = ("mutual",)
        p = self.get(
            "tube",
            sections,
            lambda: dipole(
                (0, 0, -0.25), (0, 0, 0.25), 0.001, 0.5 / 21, around=r.around, level=r.level
            ),
        )
        w = p.surface
        s = self.get("sheet", reflection, lambda: sheet((-0.15, 0, 0), 0.5, r.plate))
        b = self.get("cube", size, lambda: cube(CENTER, SIDE, r.block))
        self.port, self.sheet, self.block = p, s, b
        self.v = metal.drive(p)
        self.w = self.get("W", sections + order, lambda: metal.matrix(w, K, order=r.order))
        self.p = self.get("P", reflection + order, lambda: metal.matrix(s, K, order=r.order))
        self.wp = self.get(
            "PW",
            sections + reflection + mutual,
            lambda: coupling.mutual(s, w, K, (0.0, 0.0, 0.0), order=r.mutual),
        )
        self.d = self.get(
            "D_corrected" if self.loop_correction else "D",
            size + order,
            lambda: solid.matrix(b, K, 1.0, order=r.order, loop_correction=self.loop_correction),
        )
        self.de = self.get(
            "De", size + order, lambda: solid.matrix(b, K, 1.0, order=r.order, derivative=True)
        )
        self.xw = self.get("Xw", size + sections + mutual, lambda: self.cross(w))
        self.xp = self.get("Xp", size + reflection + mutual, lambda: self.cross(s))
        self.xw_x = self.get(
            "Xw_x", size + sections + mutual, lambda: self.cross(w, derivative=True)
        )
        self.xp_x = self.get(
            "Xp_x", size + reflection + mutual, lambda: self.cross(s, derivative=True)
        )
        return self

    def cross(self, source, move=0.0, derivative=False):
        x = coupling.mutual(
            self.block,
            source,
            K,
            (move, 0.0, 0.0),
            order=self.grid.mutual,
            dielectric=True,
            derivative=derivative,
        )
        # Keep one of the three native translation partials for this study.
        return x[0].copy() if derivative else x

    @cached_property
    def material(self):
        if self.base is not None and self.base.d is self.d:
            return self.base.material
        return Factor(self.d)

    def metal(self, plate):
        if plate not in self._metal:
            base = self.base
            if (
                base is not None
                and self.w is base.w
                and (not plate or (self.p is base.p and self.wp is base.wp))
            ):
                return base.metal(plate)
            if plate:
                z = np.block([[self.w, self.wp.T], [self.wp, self.p]])
                v = np.pad(self.v, (0, len(self.p)))
            else:
                z = self.w
                v = self.v
            self._metal[plate] = (Factor(z), v)
        return self._metal[plate]

    def evaluate(self, plate=True, omit=False, moved=None):
        m, v = self.metal(plate)
        n = len(self.v)
        xw, xp = (self.xw, self.xp) if moved is None else moved
        x = np.hstack((xw, xp)) if plate else xw
        dx = None
        if moved is None:
            dx = np.hstack((self.xw_x, self.xp_x)) if plate else self.xw_x
        if omit:
            if not plate or moved is not None:
                raise ValueError("only suppress exchange in the centered reflector case")
            x[:, n:] = 0.0
            dx[:, n:] = 0.0
        return observations(m, v, self.material, self.de, x, dx)

    def displacements(self, steps):
        """Compute both comparisons from the same shifted reactions."""
        for h in steps:
            for move in (h, -h):
                xw = self.cross(self.port.surface, move)
                xp = self.cross(self.sheet, move)
                for plate, mode in ((False, "bare"), (True, "plate")):
                    r = self.evaluate(plate, moved=(xw, xp))
                    yield mode, move, r


class Factor:
    """Keep the original matrix for checking the complete coupled residual."""

    def __init__(self, a):
        self.a = a
        self.lu = linalg.lu_factor(a)

    def solve(self, b):
        return linalg.lu_solve(self.lu, b)


def signed(q):
    """The reciprocity form reverses magnetic currents, with no conjugation."""
    y = q.copy()
    y[len(y) // 2 :] *= -1
    return y


def pair_solve(m, d, x, f, g):
    """Block Gauss-Seidel near zero contrast, with an explicit residual check."""
    norm = np.linalg.norm
    scale = np.hypot(norm(f), norm(g))
    j = m.solve(f)
    for iteration in range(1, 21):
        q = d.solve(g - x @ j)
        b = f - x.T @ signed(q)
        residual = np.hypot(norm(m.a @ j - b), norm(d.a @ q + x @ j - g)) / scale
        if residual < 2e-9:
            return j, q, iteration, residual
        j = m.solve(b)
    raise ArithmeticError(f"coupled iteration failed, residual {residual:.3g}")


def observations(m, v, d, de, x, dx):
    """Normalize to one feed ampere before testing both derivatives."""
    j, q, it, r = pair_solve(m, d, x, v, np.zeros(len(d.a), complex))
    z = 1 / (v @ j)
    j, q = z * j, z * q
    e = signed(de @ q)
    s = q @ e
    result = dict(Z=z, S=s, steps=it, residual=r)
    if dx is not None:
        g = dx @ j
        f = dx.T @ signed(q)
        zx = j @ f + signed(q) @ g
        _, dt, i2, r2 = pair_solve(m, d, x, f, g)
        qx = (zx / z) * q - dt
        result.update(Tx=2 * (qx @ e), Zx=zx, steps=max(it, i2), residual=max(r, r2))
    return result
