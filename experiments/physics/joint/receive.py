"""Illuminate the entire system and compare with radiation from a 1 V drive."""

from argparse import ArgumentParser

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from ..boundary import cube
from ..reflector import model
from ..volume import wave
from ..volume.vie import Cube
from .air import Resolution
from .coupling import Metal, Volume, solve
from .evidence import complex_columns, save
from .interpolate import CENTER, ETA, SIDE, Region
from .loaded import LOSSY
from .power import metal_far
from .transmission import Sampled, SampledBoundary

SIGHT = np.array([2, -1, 2]) / 3
ANALYZERS = {"p": np.array([-4, 2, 5]) / (3 * np.sqrt(5)), "q": np.array([1, 2, 0]) / np.sqrt(5)}


def incident(m, pol, order=8):
    """Test the 1 V/m plane wave on every metal basis function."""

    def excite(data, trial):
        phase = np.exp(1j * m.k * (data[..., :3] @ SIGHT))
        current = data[..., 3:12].reshape(*phase.shape, 3, 3)
        tests = np.einsum("ij,ijbc,c->ib", phase, current, pol)
        return trial.T @ tests.ravel()

    return np.concatenate(
        (
            excite(m.line.samples(m.k, order), m.line.trial),
            excite(m.sheet.samples(order), m.sheet.inc),
        )
    )


def illuminate(block, pol):
    """Voltage returned to the metal by the directly illuminated dielectric."""
    if isinstance(block, Volume):
        c = block.cube
        e = wave.plane(c, -SIGHT, pol) * np.exp(1j * c.k * (SIGHT @ block.center))
        moment, total = c.solve(e, block.chi, method="fft", rtol=1e-12)
        return block.operator.T @ block.mapping.transpose(moment), total
    b = block.body
    e = np.exp(1j * b.k * (b.points @ SIGHT))[:, None] * pol
    h = np.cross(-SIGHT, e) / ETA
    currents = b.solve(1 + block.chi, b.test(e, h))
    return block.sampling.feedback(currents), currents


def receive(metal, block, pol):
    """Solve the receiving problem with GMRES on the metal Schur complement."""
    extra, direct = illuminate(block, pol)
    drive = incident(metal.model, pol) + extra

    def product(i):
        return i - metal.solve(block.scatter(i)[0])

    op = LinearOperator(metal.Z.shape, matvec=product, dtype=complex)
    i, info = gmres(op, metal.solve(drive), rtol=1e-12, maxiter=4, restart=12)
    returned, state = block.scatter(i)
    residual = np.linalg.norm(metal.Z @ i - drive - returned) / np.linalg.norm(drive)
    if info or not residual < 1e-8:
        raise ArithmeticError(f"receive solve failed, status {info}, residual {residual}")
    total = direct + (state[1] if isinstance(block, Volume) else state)
    return metal.v @ i, total, residual


def transmit(metal, block):
    t = solve(metal, block, tol=1e-12)
    view = SIGHT[None, :]
    conductor = metal_far(metal.model, t.current, view)[0]
    if isinstance(block, Volume):
        phase = np.exp(1j * metal.k * (block.center @ SIGHT))
        scattered = phase * wave.far(block.cube, t.state[0], view)[0]
    else:
        scattered = block.body.far(t.state, view)[0]
    return t, conductor, scattered


def experiment(metal, make_block, *, n, method):
    block = make_block(LOSSY)
    baseline = metal_far(metal.model, metal.empty, SIGHT[None, :])[0]
    t, conductor, scattered = transmit(metal, block)
    factor = -1j * metal.k * ETA / (4 * np.pi)
    if isinstance(block, Volume):
        # The reaction derivative uses both total fields, unconjugated.
        differentiated = 1j * metal.k * block.cube.dv / ETA * t.state[1]
    else:
        dm = block.body.medium(1 + block.chi, derivative=True)
        differentiated = dm @ t.state
    for name, pol in ANALYZERS.items():
        current, receiving, residual = receive(metal, block, pol)
        field = (conductor + scattered) @ pol
        delta = field - baseline @ pol
        rx = factor * current
        slope = factor * (
            np.sum(receiving * differentiated)
            if isinstance(block, Volume)
            else block.body.reaction(receiving, differentiated)
        )
        row = dict(
            method=method,
            n=n,
            polarization=name,
            **complex_columns(
                tx=field, rx=rx, air=baseline @ pol, change=delta, cube=scattered @ pol, slope=slope
            ),
            receiver_residual=residual,
            exchange_error=abs(rx / field - 1),
            omit_error=abs((scattered @ pol) / delta),
        )
        yield row


def verify_slopes(metal, make_block, rows, step):
    def field(h):
        _, wire, body = transmit(metal, make_block(LOSSY + h))
        return wire + body

    centered = (field(step) - field(-step)) / (2 * step)
    for row in rows:
        slope = complex(row["slope_re"], row["slope_im"])
        numerical = centered @ ANALYZERS[row["polarization"]]
        row.update(
            step=step,
            **complex_columns(centered=numerical),
            derivative_error=abs(numerical / slope - 1),
        )


def setups(m, reg, fields, sizes):
    for method, n in sizes:
        if method == "volume":
            body = Cube(n, SIDE, m.k)

            def make(chi, body=body):
                return Volume(body, reg, fields[0], chi)
        elif method == "boundary":
            s = Sampled(cube(CENTER, SIDE, n, m.k, order=10), fields, reg)

            def make(chi, s=s):
                return SampledBoundary(s, chi)
        else:
            raise ValueError(method)
        yield method, n, make


def study(small):
    spec = Resolution(wire=1, plate=6, order=9) if small else Resolution()
    m = spec.assemble()
    metal = Metal(m)
    reg = Region(8 if small else 10)
    fields = model.fields(m, reg.points, order=spec.field)
    sizes = (
        [("volume", 4), ("boundary", 2)]
        if small
        else [("volume", 16), ("volume", 24), ("boundary", 4), ("boundary", 6)]
    )
    for method, n, make in setups(m, reg, fields, sizes):
        rows = list(experiment(metal, make, n=n, method=method))
        if small:
            verify_slopes(metal, make, rows, 1e-4)
        for row in rows:
            print(
                method,
                n,
                row["polarization"],
                "reciprocity",
                row["exchange_error"],
                "omission",
                row["omit_error"],
                "difference",
                row.get("derivative_error"),
                flush=True,
            )
            yield row


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--small", action="store_true")
    small = cli.parse_args().small
    results = list(study(small))
    save("receive-small.csv" if small else "receive.csv", results)
