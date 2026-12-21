"""Independent driven controls with a global passive cylinder beside the wire."""

from dataclasses import dataclass

import numpy as np

from experiments.assembly.wirecheck.cylinders import FINE
from experiments.assembly.wirecheck.doublet import QUADRATURE, ROD
from experiments.assembly.wirecheck.system import Factor, Feed, ring
from experiments.assembly.wirecheck.tables import columns
from experiments.bends import fields

from . import projection, radiation


@dataclass
class Result:
    port: object
    support_coeff: np.ndarray | None
    height: complex
    slope: complex
    wire: np.ndarray
    support: np.ndarray | None
    residual: float
    reaction_error: float


class Model:
    """Hold one unloaded wire factorization and responses to the passive modes."""

    def __init__(
        self, wire, geometry, ground, reflection, directory, *, angular=None, mutual=QUADRATURE
    ):
        self.geometry = geometry
        self.ground = ground
        self.reflection = reflection
        self.wire = wire
        a = wire.matrix(directory)
        if reflection is not None:
            a = a + reflection.wire
        self.feed = Feed(wire, a, angular)
        x, dx = wire.interaction(ROD, projection.GAP, mutual, directory)
        if reflection is not None:
            x = x + reflection.cross
        if self.feed.m != wire.angular:
            x = x[:, self.feed.cols]
            dx = dx[:, self.feed.cols]
        self.cross = x
        self.dx = dx
        self.response = None

    def finish(self, j, c, residual, reaction_error):
        port = self.feed.currents(j)
        full = np.zeros(self.geometry.wire.n, complex)
        full[self.feed.cols] = j
        w = self.geometry.wire.points(full)
        r = self.geometry.rod.points(c) if c is not None else None
        height = 0j
        slope = 0j if c is None else c @ (self.dx @ j)
        if self.ground is not None:
            height = self.ground.height.bilinear(w, r)
            if r is not None:
                slope += r.ravel() @ (self.ground.gap @ w.ravel())
        return Result(
            port, c, port.z**2 * height, 2 * port.z**2 * slope, w, r, residual, reaction_error
        )

    def bare(self):
        feed = self.feed
        residual = np.linalg.norm(feed.a @ feed.j0 - feed.b) / np.linalg.norm(feed.b)
        return self.finish(feed.j0, None, residual, 0.0)

    def loaded(self, rod=ROD, rule=FINE):
        feed = self.feed
        cols = ROD.select(rod)
        x = self.cross[cols]
        b = rod.matrix(rule)
        if self.reflection is not None:
            b += self.reflection.rod[np.ix_(cols, cols)]
        if self.response is None:
            self.response = feed.admittance.solve(self.cross.T)
        p = self.response[:, cols]
        c = Factor(b - x @ p).solve(-(x @ feed.j0))
        j = feed.j0 - p @ c
        norm = np.linalg.norm
        residual = np.hypot(norm(feed.a @ j + x.T @ c - feed.b), norm(b @ c + x @ j)) / norm(feed.b)
        z = 1 / (feed.b @ j)
        reaction = z * feed.z0 * (c @ (x @ feed.j0))
        full = np.zeros(ROD.size, complex)
        full[cols] = c
        return self.finish(j, full, residual, abs(z - feed.z0 - reaction))

    def sources(self, result, physical):
        if physical:
            xyz, j = fields.elements(result.port, order=8, around=12)
            if result.support is not None:
                other = ROD.elements(result.support_coeff, projection.GAP, extra=16)
                xyz = np.vstack((xyz, other[0]))
                j = np.vstack((j, other[1]))
            xyz[:, 2] += self.geometry.lift
            return xyz, j
        xyz, r = self.geometry.coordinates()
        if result.support is None:
            return xyz, result.wire
        return np.vstack((xyz, r)), np.vstack((result.wire, result.support))

    def record(self, name, result, *, rod=ROD, rule=radiation.Rule(), physical=False):
        soil = self.ground is not None
        loaded = result.support is not None
        xyz, j = self.sources(result, physical)
        z = result.port.z
        work = (1 / z).real / 2
        if not work > 0:
            raise ValueError("cannot normalize a non-positive input power")
        p, q = radiation.field(xyz, j, soil)
        sky, prop, evan = radiation.flux(xyz, j, soil, rule)
        pos, neg = ring(result.port, 1), ring(result.port, -1)
        return dict(
            grid=name,
            medium="soil" if soil else "free",
            support=int(loaded),
            lift_m=self.geometry.lift,
            level=self.wire.level,
            angular=self.feed.m,
            order=self.wire.order,
            support_axial=rod.axial if loaded else 0,
            support_angular=rod.angular if loaded else 0,
            **columns(
                Z=z,
                height=result.height,
                slope=result.slope,
                Fp=p,
                Fq=q,
                Fp1=p / np.sqrt(work),
                Fq1=q / np.sqrt(work),
                C=(pos + neg) / 2,
                D=(pos - neg) / 2,
            ),
            accepted_w=work,
            sky_w=sky,
            prop_w=prop,
            evan_w=evan,
            residual=result.residual,
            reaction_error=result.reaction_error,
        )
