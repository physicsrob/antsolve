"""Compute the wall response over soil with the same coated wire on each side of the subtraction."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from time import process_time

import numpy as np
from scipy.sparse import csr_matrix

from examples.feeder_clearance import doublet
from necneo.solvers.joint import round as cylinder

from ...assembly.wirecheck.system import Doublet, Feed, ring
from ...bends import surface
from ...field.reference import dyad
from ...field.slab.coupling import Coupling, Sampler
from ...field.slab.grid import CENTER, EPS, SIZE, Grid
from ...field.slab.soil import GroundWire, Reflections, SoilSystem
from ...field.slab.study import Setting, columns
from .check import validate

FINE = Setting(8, Doublet(level=2, angular=1, order=10), angular=1)
RADIUS = 0.0015
JACKET = 2.3 - 0.01j


def matched_port(wire):
    """Check the drive, frames and lifts before sharing a matrix between implementations."""
    port = doublet(wire.level, m=wire.angular)
    tube = port.surface
    for name in ("a", "origin", "tangent", "e1", "e2", "curvature", "length", "joint", "section"):
        np.testing.assert_allclose(
            getattr(tube, name), getattr(wire.tube, name), atol=1e-14, rtol=0
        )
    np.testing.assert_allclose(port.drive, wire.tube.drive, atol=1e-14, rtol=0)
    actual = cylinder.triplets(tube, wire.tube.k)
    reference = surface._maps(wire.tube, wire.angular, True)
    for (row, col, data), matrix in zip(actual, reference, strict=True):
        lifted = csr_matrix((data, (row, col)), shape=matrix.shape)
        if (matrix - lifted).nnz:
            raise ValueError("current coordinates differ")
    return port


def metal(wire, *, bare, cache):
    port = matched_port(wire)
    jacket = None
    if not bare:
        from necneo.solvers.joint._jacket import correction

        jacket = (
            correction(port.surface, wire.tube.k, RADIUS, JACKET, order=wire.order).detach().numpy()
        )
    ground = GroundWire.assemble(wire)
    matrix = wire.matrix(cache) + ground.impedance
    if jacket is not None:
        matrix += jacket
    feed = Feed(wire, matrix)
    np.testing.assert_allclose(feed.b, cylinder.drive(port), atol=1e-15, rtol=0)
    return feed, Reflections(ground), jacket


def systems(*, bare, cache):
    """Change one resolution at a time and discard the sample matrix before replacing it."""
    fine = Grid(FINE.n, FINE.order)
    feed, reflection, jacket = metal(FINE.wire, bare=bare, cache=cache)
    coupling = Coupling.compute(FINE.wire, FINE.sampler, FINE.rule)
    yield "fine", FINE, SoilSystem(feed, coupling, fine, reflection), jacket
    for n in (6, 7):
        grid = Grid(n, FINE.order)
        yield f"cells_{n}", replace(FINE, n=n), SoilSystem(feed, coupling, grid, reflection), jacket
        del grid
    if bare:
        return
    grid = Grid(FINE.n, 7)
    yield "cell_rule", replace(FINE, order=7), SoilSystem(feed, coupling, grid, reflection), jacket
    del grid, coupling
    sample = replace(FINE, sampler=Sampler((10, 5, 8)))
    coupling = Coupling.compute(sample.wire, sample.sampler, sample.rule)
    yield "sampling", sample, SoilSystem(feed, coupling, fine, reflection), jacket
    del feed, reflection, jacket, coupling
    coarse = replace(FINE, wire=replace(FINE.wire, level=1))
    feed, reflection, jacket = metal(coarse.wire, bare=False, cache=cache)
    coupling = Coupling.compute(coarse.wire, coarse.sampler, coarse.rule)
    yield "wire_axial", coarse, SoilSystem(feed, coupling, fine, reflection), jacket


def cuts(feed, state):
    """Signed axial ring current, with the same upward direction on both legs."""

    data = dict(current_z_m=8.0, voltage_V=1.0)
    for prefix, coeff in (("bare_", feed.j0), ("", state.current)):
        current = feed.currents(coeff)
        pos, neg = ring(current, 1, 8.0), ring(current, -1, 8.0)
        for key, value in columns(
            Iplus=pos, Iminus=neg, C=(pos + neg) / 2, D=(pos - neg) / 2
        ).items():
            data[prefix + key] = value
    return data


def measure(system, jacket):
    """Recompute both power balances since the original slab budget assumes a bare PEC wire."""
    state = system.solve()
    z = system.impedance(state)
    z0 = system.feed.z0
    power = system.powers(state)
    for prefix, current in (("bare_", system.feed.j0), ("", state.current)):
        coating = 0.0 if jacket is None else 0.5 * np.vdot(current, jacket @ current).real
        power[prefix + "jacket_W"] = coating
        power[prefix + "imbalance"] += coating / power[prefix + "feed_W"]
    return dict(
        **columns(air_Z=z0, wall_Z=z, dZ=z - z0, dy_Z=system.slope(state)),
        **power,
        **(cuts(system.feed, state) if jacket is not None else {}),
        iterations=state.iterations,
        residual=state.residual,
        reaction_error_ohm=abs(z - z0 - system.reaction(state)),
    )


def run(out, *, bare, cache):
    start = process_time()
    with out.open("x", newline="") as stream:
        writer = None
        for name, config, system, jacket in systems(bare=bare, cache=cache):
            print(f"{name} ready in {process_time() - start:.2f} CPU s", flush=True)
            row = dict(
                refinement=name,
                **config.row(),
                hz=config.wire.tube.hz,
                a_m=config.wire.tube.a,
                b_m=config.wire.tube.a if bare else RADIUS,
                x_m=CENTER[0],
                y_m=CENTER[1],
                z_m=CENTER[2],
                width_m=SIZE[0],
                thickness_m=SIZE[1],
                height_m=SIZE[2],
                **columns(epsilon=EPS, soil=dyad.EPS, jacket=1 if bare else JACKET),
                **measure(system, jacket),
            )
            if writer is None:
                writer = csv.DictWriter(stream, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            validate(row, bare)
            print(
                f"{name} ΔZ = {row['dZ_re']:.8f}{row['dZ_im']:+.8f}j Ω"
                f" in {process_time() - start:.2f} CPU s, peak RSS {getrusage(RUSAGE_SELF).ru_maxrss} KiB",
                flush=True,
            )
            del system, jacket


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--cache", type=Path, help="cache the uncoated free-space wire matrix")
    cli.add_argument("--bare", action="store_true", help="run the uncoated slab control")
    run(**vars(cli.parse_args()))
