"""An air/PEC approximation to the Cambridge planar launchers and uncoated wires."""

import numpy as np

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, surface


def strand(z_mm, *, sections=8, width=3, wire=32):
    """One wire with two tapered coplanar launchers. Both ports rise toward the center trace."""
    nodes, faces, drive = {}, [], []

    def vertex(xy):
        return nodes.setdefault(xy, len(nodes))

    def quad(a, b, c, d, voltage=(0, 0)):
        corners = [vertex(v) for v in (a, b, c, d)]
        # Keep all triangles counterclockwise as seen from +z.
        if (b[0] - a[0]) * (d[1] - a[1]) < 0:
            corners[1], corners[3] = corners[3], corners[1]
        faces.extend((corners[:3], [corners[2], corners[3], corners[0]]))
        drive.extend((voltage, voltage))

    # The launchers occupy |x|=250 to 380 mm. Narrow the center strip
    # to a 4a ribbon over the first 2.5 mm of wire outside each board.
    for side in (-1, 1):
        x = side * np.r_[380.0, np.linspace(375, 250, sections + 1), 247.5]
        hw = np.r_[np.full(len(x) - 1, 1.25), 0.5]
        e = 1.5 + 36 * np.expm1(4 * np.maximum(375 - abs(x[:-1]), 0) / 125) / np.expm1(4)
        for i in range(len(x) - 1):
            a, b = x[i : i + 2]
            p, q = hw[i : i + 2]
            quad((a, -p), (b, -q), (b, q), (a, p))
            if i == len(e) - 1:
                break
            for sign in (-1, 1):
                if i == 0:
                    field = [-sign / 0.00025, 0] if side < 0 else [0, -sign / 0.00025]
                    quad((a, sign * p), (b, sign * q), (b, sign * e[1]), (a, sign * e[0]), field)
                t = np.linspace(0, 1, width + 1) ** 1.5
                y, v = [sign * (h + t * (40 - h)) for h in e[i : i + 2]]
                for j in range(width):
                    quad((a, y[j]), (b, v[j]), (b, v[j + 1]), (a, y[j + 1]))
    for side in (-1, 1):
        grid = side * np.linspace(0, 247.5, wire // 2 + 1)
        for a, b in zip(grid[:-1], grid[1:], strict=True):
            quad((a, -0.5), (b, -0.5), (b, 0.5), (a, 0.5))
    plate = surface(np.array([(x, y, z_mm) for x, y in nodes]) * 0.001, np.asarray(faces))
    return tuple(
        Port(plate, np.column_stack((np.zeros_like(y), y, np.zeros_like(y))))
        for y in np.asarray(drive).T
    )


def calculate(f, n, *, order=10, mutual_order=6, **options):
    tx, rx = zip(*(strand(z, **options) for z in (0, 10, 30)[:n]), strict=True)
    model = DefaultSolver().prepare_surfaces(
        tx + rx, frequency_hz=f, order=order, mutual_order=mutual_order
    )
    y = model.admittance_matrix().numpy()
    unit = np.eye(2 * n)
    return np.linalg.solve(unit + 50 * y, unit - 50 * y)


def sweep(out, control):
    import csv

    options = {
        "nominal": {},
        "mesh": dict(sections=12, width=4, wire=48),
        "order": dict(order=14, mutual_order=7),
    }
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("wires", "index", "hz", "receive", "send", "real", "imag"))
    grids = [(2, 3), range(0, 101, 10)] if control == "nominal" else [(3,), (0, 50, 100)]
    for i in grids[1]:
        hz = 50e6 + i * (15e9 - 50e6) / 1600
        for n in grids[0]:
            s = calculate(hz, n, **options[control])
            for r, c in np.ndindex(s.shape):
                writer.writerow((n, i, hz, r + 1, c + 1, s[r, c].real, s[r, c].imag))
            out.flush()


if __name__ == "__main__":
    from argparse import ArgumentParser

    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output")
    cli.add_argument("--control", choices=("nominal", "mesh", "order"), default="nominal")
    args = cli.parse_args()
    with open(args.output, "x", newline="") as target:
        sweep(target, args.control)
