"""Open electric sheet and an oblique Antsolve wire at fixed peak voltage."""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path

import numpy as np

from ...bends import rwg
from ..joint.coupling import Metal
from ..joint.evidence import complex_columns, save
from ..joint.power import metal_far
from ..joint.receive import ANALYZERS, SIGHT
from ..reflector import model
from ..reflector.study import radiation
from .mesh import ALONG, CENTER, Grid

MOTION = np.array([-1.0, 0.0, 0.0])
PROJECTIONS = np.stack([ANALYZERS["p"], ANALYZERS["q"]])


def wire(subdivisions):
    # Rigid motion in free space leaves the Antsolve self block and mean port fixed.
    axial = model._line(subdivisions, None)
    return replace(
        axial,
        center=CENTER + axial.center[:, 2:] * ALONG,
        tangent=axial.tangent[:, 2:] * ALONG,
    )


def sheet(grid, order=12):
    mesh = grid.mesh()
    _, inc, z, _ = rwg.equation(mesh, order=order, degree=6, threads=1)
    return model.Sheet(mesh, inc, z)


def assemble(line, plate, order, shift=0.0):
    mesh = plate.mesh
    moved = replace(plate, mesh=replace(mesh, points=mesh.points + shift * MOTION))
    k = 6.283185308 * line.hz / 299.8e6
    c = model.mutual(k, line, moved, order)
    z = np.block([[line.Z, c], [c.T, plate.Z]])
    v = np.r_[line.v, np.zeros(len(plate.Z))]
    return Metal(model.Metal(line, moved, z, v, k))


def field(m, current):
    return PROJECTIONS @ metal_far(m, current, SIGHT[None, :])[0]


def observables(system):
    return np.r_[system.z0, field(system.model, system.empty)]


def derivative(system, order):
    """Differentiate the two-way solve and the sheet radiation phase."""
    m, i = system.model, system.empty
    c = model.mutual(m.k, m.line, m.sheet, order, motion=MOTION)
    w, s = i[: m.nwire], i[m.nwire :]
    di = system.solve(-np.r_[c @ s, c.T @ w])
    dz = -(m.v @ di) * system.z0**2
    # exp(+j k n.r) at the global origin. Only the plate moves.
    outgoing = di.copy()
    outgoing[m.nwire :] += 1j * m.k * (SIGHT @ MOTION) * s
    return np.r_[dz, field(m, outgoing)]


def centered(line, plate, order, step):
    def value(shift):
        return observables(assemble(line, plate, order, shift))

    return (value(step) - value(-step)) / (2 * step)


def rows(case, plate, subdivisions=2, order=6, *, steps=()):
    line = wire(subdivisions)
    system = assemble(line, plate, order)
    z, p, q = observables(system)
    power = radiation(system.model, system.empty)[0][-1]

    def row(name, slope, last):
        dz, dp, dq = slope
        return dict(
            case=name,
            **complex_columns(Z=z, P=p, Q=q, dZ=dz, dP=dp, dQ=dq),
            feed_W=(1 / z).real / 2,
            radiated_W=power,
            last=int(last),
        )

    yield row(case, derivative(system, order), case != "prediction")
    for step in steps:
        yield row(f"fd_{step}um", centered(line, plate, order, step * 1e-6), step == steps[-1])


def study():
    base = Grid()
    main = sheet(base)
    yield from rows("prediction", main, steps=(200, 100))
    yield from rows("wire", main, subdivisions=1)
    yield from rows("mutual", main, order=5)
    del main
    for case, grid in [
        ("across", replace(base, across=3)),
        ("along", replace(base, along=0.036)),
        ("rim", replace(base, rim=False)),
        ("outer", replace(base, outer=5)),
    ]:
        yield from rows(case, sheet(grid))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    output = cli.parse_args().output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    results = []
    for row in study():
        print(row["case"], row["Z_re"], row["Z_im"], row["dZ_re"], row["dZ_im"], flush=True)
        results.append(row)
    save(output / "results.csv", results)
