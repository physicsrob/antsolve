"""Resolve the small electric displacement term on a fixed octagonal aperture."""

from argparse import ArgumentParser
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from antsolve.solvers.joint import fields
from . import check, model, sector
from .model import CUT, K, RADIUS, ROOF, fixture, raised_drive
from .observations import _cut, _gauss, circulation
from .study import pack


def _line(bodies, x, order):
    """Resolve the magnetic circulation independently of disk integration."""
    u, w = _gauss(order)
    a = np.arange(8) * pi / 4
    corners = 3 * RADIUS * np.column_stack((np.cos(a), np.sin(a), np.zeros_like(a)))
    tangent = np.roll(corners, -1, axis=0) - corners
    path = corners[:, None] + u[None, :, None] * tangent[:, None]
    _, h = fields.near(raised_drive(bodies, x), K, path.reshape(-1, 3) + [0, 0, CUT])
    return np.einsum("eti,ei,t->", h.numpy().reshape(path.shape), tangent, w)


def _anchor(directory, y, cut, loop):
    """Compare against the full solver with the cached 24-ring operators."""
    bodies = model.geometry("rings24")
    full, x, _ = model.solve(bodies, directory / "matrices")
    axial = _cut(bodies[0], x[0], CUT, below=True).sum(0)
    h = _line(bodies, x, 9)
    np.testing.assert_allclose(y, full, rtol=1e-4)
    np.testing.assert_allclose([loop, cut], [h, axial[0]], rtol=1e-4)
    return pack([h, axial[0], full[0, 0]])


def measure(rings, intervals, shifted, directory, *, focus=1):
    suffix = f"f{focus}" if focus > 1 else ""
    case = f"r{rings}n{intervals}" + suffix + ("s" if shifted else "")
    cfg, m = sector.sector(rings, intervals, shift=shifted, focus=focus)
    y, x, residual = sector.solve(cfg, m, directory / "sectors")
    values, modes = np.linalg.eigh((y + y.conj().T) / 2)
    weak = modes[:, 0]
    r = fixture.radiation(cfg, m, np.column_stack((x, x @ weak)))
    bodies, j = sector.expand(m, x)
    measured = sum(b.upper.T @ a for b, a in zip(bodies, j, strict=True))
    np.testing.assert_allclose(measured, y, atol=1e-12)
    roof = _cut(bodies[0], j[0], ROOF, roof=True)
    tube = _cut(bodies[0], j[0], ROOF)
    cut, divergence, slopes = sector.slice_current(bodies[0], j[0])
    if not shifted:
        edge = _cut(bodies[0], j[0], CUT, below=True)
        np.testing.assert_allclose(cut, edge.sum(0), atol=1e-11)
    loop = _line(bodies, j, 9)
    out = dict(
        case=case,
        rings=rings,
        intervals=intervals,
        focus=focus,
        shifted=shifted,
        edges=[b.surface.n for b in bodies],
        unknowns=len(x),
        residual=residual,
        admittance=pack(y),
        weak=pack(weak),
        minimum_g=values[0],
        cuts=dict(
            roof=pack(roof.sum(0)),
            tube=pack(tube.sum(0)),
            cut=pack(cut),
            edge_defect=pack(np.max(abs(roof - tube), axis=0)),
            divergence=pack(divergence),
        ),
        radiation=pack(r),
        power_ratios=eigvalsh(r[:3, :3], (y + y.conj().T) / 2).tolist(),
        magnetic_9=pack(loop),
        slopes=pack(slopes),
    )
    print(f"{case}  magnetic minus metal {1e6 * (loop - cut[0]):.6f} uA", flush=True)
    if (rings, intervals, shifted) == (24, 2, False):
        out["full"] = _anchor(directory, y, cut[0], loop)
    low, disk, cavity = circulation(bodies, j, 5, split=True, mirror=focus > 1)
    out["inside_5"] = pack(cavity)
    out["loop_5"] = pack([low, disk])
    if case == "r24n32f4":
        out["loop_7"] = pack(circulation(bodies, j, 7, mirror=True))
    print(
        f"{case}  disk {1e6 * disk:.6f} uA  mismatch {abs((loop - cut[0]) / disk - 1):.4%}",
        flush=True,
    )
    return out


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--rings", type=int, default=24)
    cli.add_argument("--intervals", type=int, nargs="+", required=True)
    cli.add_argument(
        "--focus",
        type=int,
        choices=(1, 2, 4),
        nargs="+",
        default=[1],
        help="local refinement factors for the central eighth in grading coordinates",
    )
    cli.add_argument(
        "--shift", action="store_true", help="move internal rod rows half a grading step"
    )
    cli.add_argument("--directory", type=Path, default=Path(".build/bond"))
    args = cli.parse_args()
    for n, focus in ((n, f) for n in args.intervals for f in args.focus):
        row = measure(args.rings, n, args.shift, args.directory, focus=focus)
        path = args.directory / (row["case"] + ".json")
        path.write_text(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
        check.test(row, row["case"])


if __name__ == "__main__":
    main()
