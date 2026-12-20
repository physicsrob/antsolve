"""Focused feed comparisons and evidence regeneration. See README.md."""

import argparse
import csv
from math import log, pi
from pathlib import Path

import numpy as np
from scipy.special import zeta

from .meridian import A, EPS, ETA, SPEED, Mesh, solve
from .observables import NEAR, NOMINAL, cube, gap_derivative, radiation
from .source import transformer, translate

GAPS = (0.1, 0.5, 2)
FREQUENCIES = (285, 550)
LOAD = 2 - 0.1j
MESH = {
    "base": Mesh(),
    "rim": Mesh(rim=0.0002),
    "p4": Mesh(degree=4),
    "far": Mesh(far=1.4),
}
F0 = 299.792458


def disk_series(g):
    """Reichert and Ristivojevic, Eq. 36 through g^2, in epsilon_0 a."""
    term = log(16 * pi / g)
    return (
        pi / g
        + term
        - 1
        + g / (4 * pi) * (term**2 - 2)
        + (g / (4 * pi)) ** 2 * (2 * term**2 - 1 - 3 * zeta(3))
    )


def static():
    # Independent estimates from terminal charge and field energy.
    for level in MESH:
        for kind in ("disks", "rods", "span"):
            if kind == "disks":
                gaps = (0.01, 0.1)
            elif kind == "rods" and level in ("base", "rim"):
                gaps = (0.0001, 0.001, 0.01, *GAPS)
            else:
                gaps = GAPS if level == "base" else (0.1,)
            for g in gaps:
                mesh = MESH[level]
                r = solve(g, kind, mesh=mesh)
                other = solve(g, kind, mesh=mesh, potential=True)
                yield dict(
                    grid=level,
                    kind=kind,
                    gap=g,
                    charge=r.c,
                    energy=other,
                    plate=pi / g,
                    disk_series=disk_series(g) if kind == "disks" else "",
                    dc_dg=gap_derivative(r) if kind != "disks" else "",
                )


def _write(name, rows):
    path = Path(__file__).with_name(name + ".csv")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = None
        for row in rows:
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(
                {k: f"{v:.12g}" if not isinstance(v, str) else v for k, v in row.items()}
            )
            stream.flush()


def _dynamic(g, kind, mhz, level="base", b=0.5, eps=1):
    result = solve(g, kind, mhz, b=b, eps=eps, mesh=MESH[level])
    scale = 1j * result.k / ETA
    accepted = result.y.real / 2
    flux = radiation(result)
    row = dict(
        grid=level,
        kind=kind,
        gap=g,
        mhz=mhz,
        radius=b if kind == "rods" else "",
        collar=int(eps != 1),
        stored=len(result.h),
        radiated_W=flux,
        heat_W=result.heat,
        balance=(flux + result.heat - accepted) / accepted,
    )

    def pair(name, v):
        row[name + "_re"] = v.real if v is not None else ""
        row[name + "_im"] = v.imag if v is not None else ""

    pair("Y_S", result.y)
    pair("Z_ohm", 1 / result.y)
    pair("dY_dgap_Spm", scale * gap_derivative(result) / A if g < 4 else None)
    pair("dY_dcollar_S", scale * result.slope)
    for volume, pos in [("cube", NOMINAL), ("bead", NEAR)]:
        if eps == 1:
            slope, t = cube(result, pos, n=14)
        pair("dY_d" + volume + "_S", scale * slope if eps == 1 else None)
        pair("dx_dY_d" + volume + "_Spm", scale * t / A if eps == 1 else None)
    return row


def dynamic():
    for mhz in FREQUENCIES:
        for g in GAPS:
            for kind in ("rods", "span"):
                yield _dynamic(g, kind, mhz)
                if g == 2 and mhz == 285:
                    yield _dynamic(g, kind, mhz, eps=LOAD)
    for kind in ("rods", "span", "open"):
        yield _dynamic(500 / 21, kind, F0)


def controls():
    # Change one resolution parameter at a time for the g=2 comparison.
    for level in ("rim", "far", "p4"):
        for kind in ("rods", "span"):
            yield _dynamic(2, kind, 285, level)
            if level != "far":
                yield _dynamic(2, kind, 285, level, eps=LOAD)
    for level in ("p4", "rim"):
        for kind in ("rods", "span"):
            yield _dynamic(500 / 21, kind, F0, level)


def low():
    for g in GAPS:
        for f in (1.0, 0.5):
            result = solve(g, "rods", f)
            yield dict(
                kind="rods",
                gap=g,
                mhz=f,
                c=result.c.real,
                energy="",
                radiated_W=radiation(result),
                accepted_W=result.y.real / 2,
            )
    for kind in ("rods", "span"):
        result = solve(500 / 21, kind)
        other = solve(500 / 21, kind, potential=True)
        yield dict(
            kind=kind, gap=500 / 21, mhz=0, c=result.c, energy=other, radiated_W="", accepted_W=""
        )


def radius():
    for level, mesh in (("coarse", Mesh(2, 0.003)), ("base", Mesh())):
        for eps in (1.0, LOAD):
            small, large = (solve(2, "rods", 285, b=b, eps=eps, mesh=mesh) for b in (0.25, 0.75))
            z, w = 1 / small.y, 1 / large.y
            yield dict(
                grid=level,
                collar=int(eps != 1),
                R025=z.real,
                X025=z.imag,
                R075=w.real,
                X075=w.imag,
                error_ohm=abs(translate(small, 0.75) - w),
            )


def _records(name):
    with Path(__file__).with_name(name + ".csv").open(encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def circuit():
    """Test an aperture shunt followed by the source's exact series network."""
    c = {
        (r["kind"], float(r["gap"])): float(r["charge"])
        for r in _records("static")
        if r["grid"] == "base"
    }
    c.update(
        {
            (r["kind"], float(r["gap"])): float(r["c"])
            for r in _records("low")
            if float(r["mhz"]) == 0
        }
    )
    rows = {}
    for name in ("dynamic", "controls"):
        for r in _records(name):
            key = (r["grid"], float(r["gap"]), float(r["mhz"]))
            rows.setdefault(key, {})[r["kind"], int(r["collar"])] = r
    for (grid, g, mhz), group in rows.items():

        def observation(kind, field="Y_S", loaded=0):
            r = group[kind, loaded]
            return complex(float(r[field + "_re"]), float(r[field + "_im"]))

        def error(predicted, target):
            return 100 * abs(predicted - target) / abs(target)

        width = float(group["rods", 0]["radius"])
        k = 2 * pi * mhz * 1e6 * A / SPEED
        t, z = transformer(k, g, width)
        excess = c["rods", g] - c["span", g]
        shunt = 1j * k / ETA * excess

        def predict(y):
            edge = y + shunt
            return edge / (t * t + z * edge)

        rods, span = observation("rods"), observation("span")
        row = dict(
            grid=grid,
            gap=g,
            mhz=mhz,
            excess_fF=1e15 * EPS * A * excess,
            series_X_ohm=z.imag,
            raw=error(span, rods),
            shunt=error(span + shunt, rods),
            circuit=error(predict(span), rods),
        )
        factor = (t / (t * t + z * (span + shunt))) ** 2
        for label, field in (
            ("cube", "dY_dcube_S"),
            ("bead", "dY_dbead_S"),
            ("collar", "dY_dcollar_S"),
            ("bead_x", "dx_dY_dbead_Spm"),
        ):
            v, w = observation("rods", field), observation("span", field)
            row[label] = error(w, v)
            row[label + "_circuit"] = error(factor * w, v)
        row["finite"] = row["finite_circuit"] = ""
        if ("rods", 1) in group:
            v = observation("rods", loaded=1) - rods
            w = observation("span", loaded=1)
            row["finite"] = error(w - span, v)
            row["finite_circuit"] = error(predict(w) - predict(span), v)
        yield row


def check():
    """Small live comparisons with sign, power and gradient controls."""
    mesh = Mesh(2, 0.01)
    np.testing.assert_allclose(solve(0.1, "disks", mesh=mesh).c, disk_series(0.1), rtol=0.002)
    rods = solve(0.1, mesh=mesh)
    energy = solve(0.1, mesh=mesh, potential=True)
    np.testing.assert_allclose(rods.c, energy, rtol=0.004)
    span = solve(0.1, "span", mesh=mesh)
    np.testing.assert_allclose((rods.c - span.c) * EPS * A * 1e15, 221.25, rtol=0.002)

    tube = solve(500 / 21, "open", F0, mesh=mesh)
    np.testing.assert_allclose(1 / tube.y, 85.01334 + 49.35753j, atol=0.08)
    s, t = cube(tube)
    factor = -1j * tube.k / ETA / tube.y**2
    np.testing.assert_allclose(
        [factor * s, factor * t / A], [0.652445 + 2.658798j, 14.93759 + 109.34307j], rtol=0.005
    )
    small, large = (solve(2, mhz=285, b=r, eps=LOAD, mesh=mesh) for r in (0.25, 0.75))
    np.testing.assert_allclose(translate(small, 0.75), 1 / large.y, atol=0.001)
    assert small.heat > 0
    for r in (tube, small, large):
        np.testing.assert_allclose(radiation(r) + r.heat, r.y.real / 2, rtol=0.0003)

    # Compare material and moving-rim sensitivities on fixed connectivity.
    def value(g=2, eps=LOAD):
        return solve(g, mhz=285, b=0.75, mesh=mesh, eps=eps, base_gap=2).c

    h = 0.01
    dg = (value(2 + h) - value(2 - h)) / (2 * h)
    dc = (value(eps=LOAD + h) - value(eps=LOAD - h)) / (2 * h)
    np.testing.assert_allclose(dg, gap_derivative(large), rtol=0.0003)
    np.testing.assert_allclose(dc, large.slope, rtol=0.0003)
    x, *other = NOMINAL
    fd = (cube(tube, (x + h, *other))[0] - cube(tube, (x - h, *other))[0]) / (2 * h)
    np.testing.assert_allclose(fd, t, rtol=0.00001)
    print("Disk, rod energy, tube, source-radius and power checks passed.")
    print(
        f"Centered differences relative to the gap, collar and x derivatives "
        f"{abs(dg/gap_derivative(large)-1):.3g}, {abs(dc/large.slope-1):.3g}, {abs(fd/t-1):.3g}"
    )


if __name__ == "__main__":
    tables = dict(
        static=static, dynamic=dynamic, low=low, radius=radius, controls=controls, circuit=circuit
    )
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", nargs="*", choices=list(tables), metavar="TABLE")
    args = parser.parse_args()
    if args.check:
        check()
    else:
        for key in args.write or tables:
            _write(key, tables[key]())
