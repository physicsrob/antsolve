"""Checks that do not treat the reference implementation as physical truth."""

import csv
from dataclasses import replace

import numpy as np
import PyNEC

from ..tensor.wire import Plan
from .engine import normrel, run
from .models import RESULTS, F, Model, Wire, corpus, dipole, sloped, symmetric_fan


def rows():
    # Same physical antennas at successive subdivisions. Do not move the
    # single source segment of the fan or change its wire intersection.
    with open(RESULTS / "optimization.csv") as f:
        opt = list(csv.DictReader(f))
    for name, base in [
        ("dipole_initial", opt[0]),
        ("dipole_final", opt[1]),
        ("yagi_initial", opt[2]),
        ("yagi_final", opt[3]),
    ]:
        for n in (11, 21, 41, 81, 161):
            positions = map(float, base["centers_m"].split())
            lengths = map(float, base["lengths_m"].split())
            wires = tuple(
                Wire(i, n, (x, 0, -length / 2), (x, 0, length / 2))
                for i, (x, length) in enumerate(zip(positions, lengths), 1)
            )
            yield name, n, Model(wires, ((1 if len(wires) == 1 else 2, (n + 1) // 2, 1.0),))
    for angle in (5, 30, 60):
        for n in (6, 10, 14, 20, 30, 40, 60):
            yield "fan_" + str(angle), n, symmetric_fan(angle, n)
    for n in (7, 11, 21, 41, 81, 161, 321):
        for ek in (False, True):
            yield ("extended" if ek else "thin"), n, replace(dipole(n), ek=ek)


def mesh():
    for name, n, m in rows():
        a, _ = run(PyNEC, m)
        z = a["impedance"][0]
        gamma2 = abs((z - 50) / (z + 50)) ** 2
        gain = a["gain"][30, 0]
        yield dict(
            name=name,
            n=n,
            total=m.n,
            min_length_radius=min(
                np.linalg.norm(np.subtract(w.a, w.b)) / (w.radius * w.n) for w in m.wires
            ),
            R=z.real,
            X=z.imag,
            mismatch=gamma2,
            sky_fraction=a["sky_fraction"],
            gain_x_db=gain,
            realized_x_db=gain + 10 * np.log10(1 - gamma2),
        )


def sweep():
    # 0.001 m radius and 0.5 m length at the 1 m nominal wavelength.
    # Keep the lower tip above ground; height here is minimum wire height.
    for angle in (0, 45, 90):
        for clearance in (0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0):
            h = clearance + 0.25 * np.sin(np.deg2rad(angle))
            for gn in [0, 1, 2]:
                m = sloped(angle, h, gn)
                a, _ = run(PyNEC, m)
                z = a["impedance"][0]
                rel = ""
                if gn in [0, 1]:
                    p = Plan(m)
                    _, _, _, (u, _, w) = p.solve(order="legacy")
                    rel = abs(1 / (u + w)[p.feeds[0]] / z - 1)
                yield dict(
                    angle=angle,
                    clearance_m=clearance,
                    gn=gn,
                    R=z.real,
                    X=z.imag,
                    sky_fraction=a["sky_fraction"],
                    peak_db=a["gain"].max(),
                    tensor_port_rel=rel,
                )


def tests():
    p = Plan(dipole())
    z, b, c, abc = p.solve(order="legacy")
    currents = abc[0] + abc[2]

    def discrepancy(name, a, b):
        return dict(check=name, relative=normrel(np.array(a), np.array(b)))

    yield discrepancy("reflected_current", currents, currents[::-1])
    m = dipole()
    for label, v, scale in [
        ("translated", np.array([0.1, -0.2, 0.05]), 1.0),
        ("scaled", np.zeros(3), 10.0),
    ]:
        wire = m.wires[0]
        w = replace(
            wire,
            a=tuple(np.array(wire.a) * scale + v),
            b=tuple(np.array(wire.b) * scale + v),
            radius=wire.radius * scale,
        )
        shifted = Plan(replace(m, wires=(w,), f=F / scale))
        _, _, _, (a, _, d) = shifted.solve(order="legacy")
        yield discrepancy(label, a + d, currents)
    p = Plan(dict(corpus())["phased"])
    v = p.voltage
    one = v * (p.idx < 21)
    two = v - one
    parts = []
    for drive in (one, two, v):
        _, _, _, (a, _, d) = p.solve(voltage=drive, order="legacy")
        parts.append(a + d)
    yield discrepancy("superposition", parts[0] + parts[1], parts[2])
    yield discrepancy("port_reciprocity", parts[0][31], parts[1][10] / 1j)
    yield discrepancy("split_rejoin", Plan(dict(corpus())["split"]).solve(order="legacy")[0], z)
    # Short, center-fed, approximately triangular current distribution.
    for L in [0.05, 0.025, 0.0125]:
        mm = dipole(21, L, L / 5000)
        out, _ = run(PyNEC, mm)
        yield discrepancy("short_R_" + str(L), out["impedance"][0].real, 20 * np.pi**2 * L**2)
        yield discrepancy("short_D_" + str(L), 10 ** (out["gain"].max() / 10), 1.5)


def angular():
    for key in ("half", "fan_5", "manual3_g1", "inverted_v", "folded"):
        m = dict(corpus())[key]
        for step in (10, 5, 3, 2, 1):
            a, _ = run(PyNEC, m, True, step, 2 * step)
            yield dict(name=key, step_deg=step, sky_fraction=a["sky_fraction"])


if __name__ == "__main__":
    for name, fn in [
        ("mesh", mesh),
        ("heights", sweep),
        ("invariants", tests),
        ("angular", angular),
    ]:
        with open(RESULTS / (name + ".csv"), "w") as f:
            for i, row in enumerate(fn()):
                if not i:
                    w = csv.DictWriter(f, row.keys())
                    w.writeheader()
                w.writerow(row)
