"""Drive the independent centreline through the voxel wall and Sommerfeld reference."""

from argparse import ArgumentParser
from dataclasses import dataclass
from pathlib import Path
from time import process_time

import numpy as np
from scipy.sparse import csr_matrix

from experiments.assembly.wirecheck.system import Factor
from experiments.field.reference import dyad, matrix, radiation
from experiments.field.slab.coupling import Coupling, Sampler
from experiments.field.slab.grid import Grid
from experiments.field.slab.soil import GroundWire, Reflections, SoilSystem

from .cuts import Balance, save
from .edge import centerline
from .line import K, ETA, free, gauss, wire

# Main profile, axial control, cell control, separate quadrature test, narrower drive.
SETTINGS = {
    "line": (2, 8),
    "axial": (1, 8),
    "cells": (2, 6),
    "order": (2, 8),
    "narrow": (2, 8),
    "local": (2, 8),
}


@dataclass
class Points:
    """Cartesian dipole moments for line cells, including the quadrature weights."""

    xyz: np.ndarray
    direction: np.ndarray
    weights: csr_matrix

    @property
    def n(self):
        return self.weights.shape[0]

    def points(self, current):
        return self.direction * (self.weights.T @ current)[:, None]

    def test(self, field):
        projected = np.einsum("pa,paf->pf", self.direction, field.reshape(len(self.xyz), 3, -1))
        return self.weights @ projected


def moments(w, q, *, near=False):
    t, weights = gauss(q)
    count = np.ones(len(w.length), int)
    if near:
        # Split long panels that view the nearest face across ~200 mm.
        below = w.med[:, 2] < 5
        count[below] = np.ceil(w.length[below] / 0.20).astype(int)
    panels = np.repeat(np.arange(len(count)), count)
    offset = np.arange(len(panels)) - np.repeat(np.cumsum(count) - count, count)
    s = ((offset[:, None] + t) / count[panels, None]).ravel()
    ds = np.outer(w.length[panels] / count[panels], weights).ravel()
    ix = np.repeat(panels, q)
    xyz = w.nodes[ix] + s[:, None] * w.vector[ix]
    values = np.r_[ds * (1 - s), ds * s]
    indices = (np.r_[ix, ix + 1], np.tile(np.arange(len(s)), 2))
    projection = csr_matrix((values, indices), shape=(w.n + 2, len(s)))[1:-1]
    return Points(xyz, w.unit[ix], projection)


def illuminate(view, targets):
    """Evaluate (k² I + Hessian) G directly on point current elements."""
    output = np.empty((len(targets), 3, view.n), complex)
    stride = max(1, 100000 // len(view.xyz))
    for i in range(0, len(targets), stride):
        target = targets[i : i + stride]
        dr = target[None, :, :] - view.xyz[:, None, :]
        r2 = np.einsum("ijk,ijk->ij", dr, dr)
        r = np.sqrt(r2)
        g = (-1j * ETA / (4 * np.pi * K)) * np.exp(-1j * K * r) / r
        u = (1 + 1j * K * r) / r2
        tangential = g * (K * K - u)
        radial = g * (3 * u - K * K) * np.einsum("ijk,ik->ij", dr, view.direction) / r2
        for axis in range(3):
            e = tangential * view.direction[:, axis, None] + radial * dr[:, :, axis]
            output[i : i + stride, axis, :] = (view.weights @ e).T
    return output.reshape(-1, view.n)


class Feed:
    """Port and factorization required by the wall's reciprocal return operator."""

    def __init__(self, metal, matrix, *, short=False):
        self.cols = np.arange(metal.n)
        self.a = matrix
        self.b = metal.drive(short)
        self.admittance = Factor(matrix)
        self.j0 = self.admittance.solve(self.b)
        self.z0 = 1 / (self.b @ self.j0)


def power(feed, current, heat, flux, wall, residual):
    copper, jacket = (0.5 * np.vdot(current, h @ current).real for h in heat)
    drive = feed.b @ current
    return Balance(
        complex(1 / drive),
        float(0.5 * drive.real),
        float(flux[0]),
        float(flux[1] + flux[2]),
        float(copper),
        float(jacket),
        float(wall),
        float(residual),
    )


def solve(out, *, offset=False, cases=tuple(SETTINGS)):
    start = process_time()
    suffix = "offset" if offset else "equal"
    out.mkdir(parents=True, exist_ok=True)
    for level, high, local in (
        (2, False, False),
        (1, False, False),
        (2, True, False),
        (2, False, True),
    ):
        group = [
            (name + "_" + suffix, n)
            for name, (lev, n) in SETTINGS.items()
            if name in cases
            and (lev, name == "order", name == "local") == (level, high, local)
            and not (offset and name in ("order", "narrow"))
            and not (out / f"{name}_{suffix}_wall.csv").exists()
        ]
        if not group:
            continue
        model = wire(int(offset), level=level)
        if local:
            model = centerline(model)
        air, copper, coat = free(model, order=10 if high else 6)
        view = moments(model, 3 if high else 2)
        table = dyad.table()
        reflected = matrix.projected(view, view, matrix.fill(view.xyz, view.xyz, table))
        earth = GroundWire(view, reflected, table)
        print("wire", level, model.n, process_time() - start, flush=True)
        reflection = Reflections(earth)
        sampler = Sampler((12, 6, 10) if high else (10, 5, 8))
        source = moments(model, 12 if high else 8, near=True)
        coupling = Coupling(sampler, illuminate(source, sampler.points))
        print("wall coupling", level, process_time() - start, flush=True)
        metal = air + reflected + copper + coat
        for name, n in group:
            unloaded = out / f"{name}_no_wall.csv"
            feed = Feed(model, metal, short=name.startswith("narrow"))
            if not unloaded.exists():
                current = feed.j0
                flux = radiation.flux(view.xyz, view.points(current), True)
                err = np.linalg.norm(metal @ current - feed.b) / np.linalg.norm(feed.b)
                p = power(feed, current, (copper, coat), flux, 0, err)
                save(unloaded, name, "no_wall", p, *model.pair(current))
            coupled = SoilSystem(feed, coupling, Grid(n), reflection)
            state = coupled.solve()
            flux = radiation.flux(*coupled.points(state), True)
            absorbed = (
                -0.5
                * coupled.grid.alpha.imag
                * coupled.chi.imag
                * np.vdot(state.field, state.field).real
            )
            p = power(feed, state.current, (copper, coat), flux, absorbed, state.residual)
            save(out / f"{name}_wall.csv", name, "wall", p, *model.pair(state.current))
            print(name, "complete", process_time() - start, flush=True)
            del coupled, state
        del coupling, reflection


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--offset", action="store_true")
    cli.add_argument("--cases", nargs="+", choices=SETTINGS, default=tuple(SETTINGS))
    solve(**vars(cli.parse_args()))
