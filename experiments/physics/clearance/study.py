"""Check the 15 mm reflector slope by independent geometry and basis changes."""

from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np

from . import model, peers, radiation
from .plate import Axis, L, Plate

GAP = 0.015


def parts(z, d, vector, charge):
    return dict(
        R=z.real,
        X=z.imag,
        dR=d.real,
        dX=d.imag,
        vector_re=vector.real,
        vector_im=vector.imag,
        charge_re=charge.real,
        charge_im=charge.imag,
    )


def ladder():
    """Global changes of plate density at two fixed tube resolutions."""
    for n, m, ny, nz, focus, order, axial in (
        (32, 1, 8, 8, False, 10, 384),
        (32, 1, 16, 16, False, 10, 384),
        (32, 1, 16, 16, True, 10, 384),
        (32, 1, 24, 24, True, 10, 384),
        (32, 1, 32, 32, True, 10, 384),
        (32, 1, 48, 32, True, 10, 384),
        (64, 2, 48, 48, True, 12, 512),
        (64, 2, 64, 48, True, 12, 512),
        (64, 2, 64, 64, True, 12, 512),
        (64, 2, 64, 64, True, 16, 768),
    ):
        sheet = model.grid(ny, nz, focus=focus)
        result = model.run(sheet, n, m, GAP, order=order, axial=axial)
        yield dict(
            n=n,
            m=m,
            ny=ny,
            nz=nz,
            focus=int(focus),
            order=order,
            axial=axial,
            **parts(result.z, result.slope, result.vector, result.charge),
            residual=result.residual,
        )


def refine(sheet, axis, region, factor=2):
    """Split selected intervals on each half by inserting interior knots."""
    original = getattr(sheet, axis)
    u = original.positive
    start, width = u[:-1][region], np.diff(u)[region]
    extra = start[:, None] + np.outer(width, np.arange(1, factor) / factor)
    new = Axis(np.sort(np.r_[u, extra.ravel()]), original.odd_hat)
    return Plate(new, sheet.z) if axis == "y" else Plate(sheet.y, new)


def local():
    """The outer square, circular tube and physical drive stay fixed throughout."""
    coarse = model.grid(16, 16, focus=False)
    anchor = model.grid(24, 24)
    for label, sheet, n, m in (
        ("coarse", coarse, 32, 2),
        ("under", refine(coarse, "y", slice(0, 1), 5), 32, 2),
        ("outer", refine(coarse, "y", slice(-1, None), 5), 32, 2),
        ("anchor", anchor, 32, 2),
        ("y_strip", refine(anchor, "y", slice(0, 4)), 32, 2),
        ("y_middle", refine(anchor, "y", slice(4, 8)), 32, 2),
        ("y_rim", refine(anchor, "y", slice(8, 12)), 32, 2),
        ("z_middle", refine(anchor, "z", slice(0, 8)), 32, 2),
        ("z_rim", refine(anchor, "z", slice(8, 12)), 32, 2),
        ("axial", anchor, 64, 2),
        ("angular", anchor, 32, 3),
        ("uniform", anchor, 32, 0),
    ):
        r = model.run(sheet, n, m, GAP, order=10, axial=384)
        rad = radiation.power(sheet, n, m, GAP, r)
        accepted = (1 / r.z).real / 2
        # At z=0 only the central longitudinal hat has nonzero trace.
        start = (2 * m + 1) * n
        trace = r.coefficients[start : start + sheet.y.n * sheet.z.n : sheet.z.n]
        y = sheet.y.positive
        fraction = np.clip((GAP / L - y[:-1]) / np.diff(y), 0, 1)
        returned = 2 * r.z * (fraction @ trace)
        yield dict(
            case=label,
            n=n,
            m=m,
            ny=2 * sheet.y.n,
            nz=2 * sheet.z.n,
            **parts(r.z, r.slope, r.vector, r.charge),
            residual=r.residual,
            strip_re=returned.real,
            strip_im=returned.imag,
            accepted_W=accepted,
            radiated_W=rad,
            balance=rad / accepted - 1,
        )


def shifts():
    sheet = model.grid(16, 16)
    tube, plate = model.tube(16, 1), sheet.matrix(10)

    def moved(shift):
        c = model.coupling(sheet, 16, 1, GAP + shift, order=10, axial=320)
        return model.solve(tube, plate, c)

    ref = moved(0)
    for h in (0.0005, 0.00025, 0.000125):
        minus, plus = (moved(s * h).z for s in (-1, 1))
        d = (plus - minus) / (2 * h)
        yield dict(
            h_m=h,
            R_minus=minus.real,
            X_minus=minus.imag,
            R_plus=plus.real,
            X_plus=plus.imag,
            dR=d.real,
            dX=d.imag,
            target_re=ref.slope.real,
            target_im=ref.slope.imag,
            rel_error=abs(d / ref.slope - 1),
        )


def mixed():
    for focus in (False, True):
        yield dict(focus=int(focus), **parts(*peers.mixed(focus)))


def triangle():
    h = 0.000125
    for focus in (False, True):
        a, b, d, balance = peers.triangle(focus, h)
        yield dict(
            focus=int(focus),
            h_m=h,
            R_minus=a.real,
            X_minus=a.imag,
            R_plus=b.real,
            X_plus=b.imag,
            dR=d.real,
            dX=d.imag,
            max_balance_error=balance,
        )


def image():
    for n, m in ((24, 0), (24, 2), (64, 2), (96, 2)):
        z, d = peers.image(n, m)
        yield dict(n=n, m=m, R=z.real, X=z.imag, dR=d.real, dX=d.imag)


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = None
        for row in rows:
            if writer is None:
                writer = csv.DictWriter(f, row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(
                {
                    k: format(x, ".12g") if isinstance(x, (float, np.floating)) else x
                    for k, x in row.items()
                }
            )


def main():
    tables = {f.__name__: f for f in (local, shifts, ladder, mixed, triangle, image)}
    p = ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--table", choices=tables, action="append")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for name in args.table or tables:
        save(args.out / f"{name}.csv", tables[name]())


if __name__ == "__main__":
    main()
