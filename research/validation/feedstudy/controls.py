"""Change the launch, its geometry, and the numerical resolution separately."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path
import numpy as np
from scipy import linalg

from antsolve import DefaultSolver
from antsolve.solvers.axial import CoaxialFeed
from antsolve.solvers.joint import metal
from antsolve.solvers.joint.types import Port, K_PER_HZ
from ..square import sector
from .launch import A, B, HEIGHT, Fixture, build, power, solve

F = 1140


def _weights(body, roof, width):
    """Exactly integrate each triangular current basis in an axial drive band.

    The lower plane is the roof. For a triangle spanning h in z use t
    between zero and one. If two vertices are high, its area density is
    2t. If two are low it is 2(1-t). The basis on that face is signed
    (r - opposite vertex) / (2 area). The source field is zhat / width.
    """
    z = body.xyz[:, :, 2]
    z0 = z.min(axis=1)
    h = z.max(axis=1) - z0
    use = (z0 >= roof) & (z0 < roof + width) & (h > 0)
    h = h[use, None]
    t = (z[use] - z0[use, None]) / h
    u = np.minimum(1.0, (roof + width - z0[use, None]) / h)
    high = u**3 / 3 - t * u**2 / 2
    low = u**2 / 2 - t * u - high
    one = np.where(t.sum(axis=1, keepdims=True) == 2, high, low)
    labels = body.mapping[use]
    terms = np.sign(labels) * h / width * one
    return np.bincount(abs(labels.ravel()), terms.ravel(), minlength=body.n + 1)[1:]


def band(position, cap=True):
    """Remove the shield and fill the aperture, keeping the same exterior triangles."""
    cfg = Fixture(position=position, line=0, depth=0.0, cap=cap)
    diag = position == "corner"
    group = sector.DIAGONAL if diag else sector.D4
    reduce = sector.diagonal if diag else sector.eighth
    body = build(cfg)
    dummy = Port(body, np.zeros_like(body.triangles, dtype=float))
    s = reduce(dummy).surface
    widths = (0.001875, 0.00375, 0.0075, 0.015)
    rhs = np.column_stack([_weights(s, cfg.roof, d) for d in widths])
    # The last band coincides with a ring. Its integral must agree with
    # the public triangular drive to floating point roundoff.
    field = np.zeros_like(s.triangles, dtype=float)
    z = s.xyz[:, :, 2]
    field[
        (z.min(axis=1) >= cfg.roof)
        & (z.max(axis=1) <= cfg.roof + widths[-1])
        & (z.max(axis=1) > cfg.roof),
        2,
    ] = 1 / widths[-1]
    error = abs(rhs[:, -1] - metal.drive(Port(s, field))).max()
    if error > 1e-12:
        raise ArithmeticError(f"inconsistent axial source integral: {error:g}")
    k = F * 1e6 * K_PER_HZ
    z = sector.matrix(s, k, order=8, diagonal=diag)
    j = linalg.solve(z, rhs, assume_a="sym")
    y = len(group) * rhs.T @ j
    res = (np.linalg.norm(z @ j - rhs, axis=0) / np.linalg.norm(rhs, axis=0)).max()
    radiated = power(group, s, j, k)
    return dict(
        unknowns=s.n,
        **{
            f"{k}{w}": v
            for w, q in zip((1, 2, 4, 8), y.diagonal() * 1000)
            for k, v in [("G", q.real), ("B", q.imag)]
        },
        weight=error,
        residual=res,
        exchange_S=abs(y - y.T).max(),
        min_G_mS=1000 * np.linalg.eigvalsh((y + y.conj().T) / 2).min(),
        balance=np.max(abs(radiated / y.diagonal().real - 1)),
    )


def axis(level):
    tx = DefaultSolver().solve_monopole(
        height=HEIGHT,
        radius=A,
        frequency_hz=F * 1e6,
        feed=CoaxialFeed(A, B),
        screen_radius=0.05,
        level=level,
    )
    y = 1000 / tx.impedance.item()
    return dict(
        level=level,
        G_mS=y.real,
        B_mS=y.imag,
        residual=tx.relative_residual,
        balance=abs((tx.radiated_power(order=48) / tx.accepted_power).item() - 1),
    )


def controls():
    for case, params in [
        ("step", dict(pin=A / 2, wall=B / 2, pin_height=2 * A)),
        ("length", dict(length=HEIGHT + 2 * A)),
        ("plate", dict(screen=1.05, margins=11)),
        ("mesh", dict(axial=36, sides=6, rings=16, margins=10, line=40)),
    ]:
        for p in ("center", "corner"):
            yield p, case, Fixture(position=p, **params)
    disk = Fixture(position="disk", sides=12)
    yield "disk", "nominal", disk
    yield "disk", "mesh", replace(disk, axial=48, sides=18, rings=16, around=24, line=40)


def records(mode):
    if mode == "axis":
        for n in (1, 2):
            yield axis(n)
    elif mode == "band":
        for p in ("center", "corner"):
            for cap in (True, False):
                yield dict(position=p, cap=int(cap), **band(p, cap))
    else:
        for p, case, cfg in controls():
            yield dict(position=p, mhz=F, case=case, **solve(cfg, F))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["axis", "band", "controls"])
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    with args.path.open("x") as f:
        writer = None
        for r in records(args.mode):
            if writer is None:
                writer = csv.DictWriter(f, tuple(r), lineterminator="\n")
                writer.writeheader()
            writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in r.items()})
            f.flush()
            print(r, flush=True)


if __name__ == "__main__":
    main()
