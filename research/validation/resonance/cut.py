"""Given a target frequency, find the length that each finite model would recommend."""

from dataclasses import replace

from ..square.check import ARCHIVE, read, rows
from ..square.wire import HERE, geometry
from .predict import COLUMNS, arguments, collect, native_result, surface_result

TRACE = [*COLUMNS[:4], "cut_mm", *COLUMNS[4:]]


def anchors():
    """Reuse the archived calculations at each original length and design target."""
    laboratory, sheets = read(ARCHIVE)
    records = {}
    for key, r in sheets.items():
        case, h = key
        if case in ("coarse", "square"):
            records[h, "default", 1 if case == "coarse" else 2] = dict(
                r, size=r["unknowns"], power_defect=r["balance"]
            )
    for r in rows(HERE / "wire.csv"):
        key = int(r["height_mm"]), r["solver"], int(r["level"])
        if key in records:
            raise ValueError(f"duplicate wire screen {key}")
        records[key] = dict(r, size=r["segments"], power_defect=abs(float(r["power_ratio"]) - 1))
    out = {}
    for key, row in records.items():
        if float(row["MHz"]) != float(laboratory[key[0]]["MHz"]):
            raise ValueError(f"wrong target {key}")
        out[key] = (float(row["MHz"]), {k: row.get(k, "") for k in COLUMNS[4:]})
    return out


def initial(height, anchor):
    x = float(anchor["image_X_ohm"])
    if x == 0:
        return height, 0.92 * height, 1.08 * height
    return height, (1.08 if x < 0 else 0.92) * height


def cut_wire(deck, cut_mm):
    # Only the z coordinate of the upper endpoint changes. The segment carrying
    # the source, all radii, connectivity and all segment counts stay fixed.
    feed, body, *screen = deck.metal
    fields = body.split()
    fields[8] = f"{cut_mm / 1000:.10g}"
    return replace(deck, metal=(feed, " ".join(fields), *screen))


def cut_tube(port, span, cut_mm):
    """Keep both graded end regions intact. Stretch the intervening axial cells."""
    import numpy as np
    from antsolve.solvers.joint.mesh import surface

    s = port.surface
    points = s.points.copy()
    z = points[:, 2]
    length = z.max()
    distance = cut_mm / 1000 - length
    z += distance * np.clip((z - 2 * span) / (length - 4 * span), 0, 1)
    return replace(port, surface=surface(points, s.triangles))


def family(height, solver, level, paths, reference):
    mhz, anchor = reference[height, solver, level]
    if solver == "default":
        from ..square.model import geometry as sheet, grid
        from ..square.sector import eighth

        length = height / 1000
        port, span = sheet(length, grid(length, mhz, level - 1))
        base = eighth(port)

        def calculate(cut):
            if cut == height:
                return anchor
            return surface_result(cut_tube(base, span, cut), span, mhz)
    else:
        deck, _, _, span, segments = geometry(height, mhz, level)

        def calculate(cut):
            if cut == height:
                return anchor
            return native_result(paths, solver, cut_wire(deck, cut), span, segments, mhz)

    inputs = dict(height_mm=height, solver=solver, level=level, MHz=mhz)
    return inputs, "cut_mm", initial(height, anchor), calculate


if __name__ == "__main__":
    args = arguments(__doc__)
    reference = anchors()

    def setup(height, solver, level):
        return family(height, solver, level, args.native, reference)

    cases = [(h, s, n) for h in args.height for s in args.solver for n in args.level]
    collect(args.trace, TRACE, cases, setup)
