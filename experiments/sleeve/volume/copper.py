"""Check a copper doublet by solving simultaneously for wire and jacket currents."""

from argparse import ArgumentParser
from copy import copy
from dataclasses import dataclass, replace
from functools import cached_property
from pathlib import Path
from time import process_time

import numpy as np

from examples.feeder_clearance import COPPER
from antsolve.solvers.joint import Jacket, _jacket, loss
from antsolve.solvers.joint.types import ETA
from tests.joint import test_loss

from ...assembly.records import save
from ...assembly.wirecheck.system import Factor
from ...field.reference import dyad
from ...field.slab.grid import CENTER, EPS, SIZE, Grid
from ...field.slab.soil import SoilSystem
from . import study


@dataclass
class Physical:
    """Factored system on J and p. Only H = J + Wp illuminates the wall."""

    a: np.ndarray
    b: np.ndarray
    cols: np.ndarray
    lift: np.ndarray
    dissipation: np.ndarray

    @cached_property
    def admittance(self):
        return Factor(self.a)

    @cached_property
    def j0(self):
        return self.admittance.solve(self.b)

    def exterior(self, x):
        n = len(self.cols)
        return x[:n] + self.lift @ x[n:]

    def jacket_watts(self, x):
        p = x[len(self.cols) :]
        return np.vdot(p, self.dissipation @ p).real


class Coupled(SoilSystem):
    """Use the volume solver's integral equations with an expanded wire system."""

    def wire(self, x):
        return super().wire(self.feed.exterior(x))

    def feedback(self, moment):
        r = super().feedback(moment)
        return np.r_[r, self.feed.lift.T @ r]


def expand(z, resistance, coupling, local, w):
    """Express the exterior reaction on J + Wp. Apply metal impedance only to J."""
    cross = z @ w + coupling
    inside = local + w.T @ cross + coupling.T @ w
    return np.block([[z + resistance, cross], [cross.T, inside]])


def build(wire, reference, tube, resistance, coated):
    if not coated:
        return Physical(
            reference.a + resistance,
            reference.b,
            reference.cols,
            np.empty((len(reference.b), 0)),
            np.empty((0, 0)),
        )
    k = wire.tube.k
    layers = _jacket.layers((tube,), k, Jacket(study.RADIUS, study.JACKET))
    # Take only lossless metal interaction kernels. No reduced matrix,
    # modified RHS, back substitution or loss correction from eliminate().
    bound, link, lift, (mass,) = _jacket._blocks(
        (tube,), k, layers, (), wire.order, wire.order, {}, ()
    )
    chi = study.JACKET - 1
    scale = 1j * k * ETA
    w = lift.numpy()
    local = -scale * (mass.numpy() / chi + bound.numpy())
    matrix = expand(reference.a, resistance, scale * link.numpy(), local, w)
    drive = np.r_[reference.b, np.zeros(w.shape[1])]
    heat = (-0.5 * k * ETA * chi.imag / abs(chi) ** 2) * mass.numpy()
    return Physical(matrix, drive, reference.cols, w, heat)


def work(tube, hz, current, resistance):
    """Integrate J* E on the actual tube using a continued fraction for diffusion."""
    sampled = 0.5 * test_loss.integrate(tube, hz, current)
    matrix = 0.5 * np.vdot(current, resistance @ current)
    return sampled.real, abs(matrix / sampled - 1)


def observe(full, projection, reference, tube, resistance, hz, coupling, grid, reflection):
    # Reuse only the existing radiation and measurement routines on the
    # two solved states. Keep the metal vector for terminal and leg currents.
    n = len(reference.b)
    feed = copy(reference)
    feed.j0 = projection.exterior(projection.j0)
    feed.metal0 = projection.j0[:n]
    feed.z0 = 1 / (feed.b @ feed.metal0)
    feed.heat0 = projection.jacket_watts(projection.j0)
    wall = study.Wall(feed, coupling, grid, reflection)
    state = study.Solution(
        **vars(replace(full, current=projection.exterior(full.current))),
        metal=full.current[:n],
        jacket_W=projection.jacket_watts(full.current),
    )
    z = wall.impedance(state)
    power = wall.powers(state)
    for prefix, j in (("bare_", feed.metal0), ("", state.metal)):
        watts, discrepancy = work(tube, hz, j, resistance)
        power[prefix + "metal_W"] = watts
        power[prefix + "work_error"] = discrepancy
        power[prefix + "imbalance"] += watts / power[prefix + "feed_W"]
    return dict(
        **study.columns(air_Z=feed.z0, wall_Z=z, dZ=z - feed.z0, dy_Z=wall.slope(state)),
        **power,
        **study.cuts(feed, state),
        iterations=full.iterations,
        residual=full.residual,
        reaction_error_ohm=abs(z - feed.z0 - wall.reaction(state)),
    )


def run(out, *, cache):
    if out.exists():
        raise FileExistsError(out)
    start = process_time()
    setup = study.FINE
    wire = setup.wire
    reference, reflection = study.metal(wire, bare=True, cache=cache)
    tube = study.matched_port(wire).surface
    if (tube.a, COPPER) != (test_loss.A, test_loss.CU):
        raise ValueError("the independent diffusion control uses different stock")
    resistance = loss.matrix(tube, wire.tube.k, COPPER)
    coupling = study.Coupling.compute(wire, setup.sampler, setup.rule)
    rows = []
    for coated in (False, True):
        projection = build(wire, reference, tube, resistance, coated)
        print(
            f"Coated {coated}, {len(projection.b)} wire variables in {process_time() - start:.2f}s"
        )
        for n in (7, 8):
            grid = Grid(n, setup.order)
            state = Coupled(projection, coupling, grid, reflection).solve()
            result = observe(
                state,
                projection,
                reference,
                tube,
                resistance,
                wire.tube.hz,
                coupling,
                grid,
                reflection,
            )
            row = dict(
                **replace(setup, n=n).row(),
                hz=wire.tube.hz,
                a_m=tube.a,
                b_m=study.RADIUS if coated else tube.a,
                sigma_s_m=COPPER,
                x_m=CENTER[0],
                y_m=CENTER[1],
                z_m=CENTER[2],
                width_m=SIZE[0],
                thickness_m=SIZE[1],
                height_m=SIZE[2],
                **study.columns(epsilon=EPS, soil=dyad.EPS, jacket=study.JACKET if coated else 1),
                **result,
            )
            rows.append(row)
            save(out, rows)
            print(
                f"{n} cells, shift {row['dZ_re']:.8f}{row['dZ_im']:+.8f}j Ω, "
                f"power {row['imbalance']:+.4g}, {process_time() - start:.2f} CPU s"
            )
            del grid
        del projection


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--cache", type=Path)
    run(**vars(cli.parse_args()))
