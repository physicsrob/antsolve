"""Free-space power balance of an explicit doublet feeder. Research only."""

import argparse
import csv
from dataclasses import replace
from math import pi, sqrt
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from antsolve import Model, Wire
from antsolve.kernels import Plan


def doublet(arm, line, *, spacing=0.1, offset=0.0):
    """Two 10 m arms and a 14 m parallel pair. The only bridge is the drive."""
    h = spacing / 2
    z = 15 - sqrt(14**2 - offset**2)
    left, right = (0, -h, 15), (0, h, 15)
    a, b = (offset, -h, z), (offset, h, z)
    wires = (
        Wire(1, arm, left, (-10, -h, 15), 0.001),
        Wire(2, arm, right, (10, h, 15), 0.001),
        Wire(3, line, a, left, 0.001),
        Wire(4, line, b, right, 0.001),
        Wire(5, 1, a, b, 0.001),
    )
    return Model(wires, sources=((5, 1, 1 + 0j),), f=7.1)


def refined(*, antenna, source):
    """Subdivide only the end regions of the 1 m mesh. Keep the drive fixed."""
    base = doublet(10, 14)
    cuts = (0, 0.1, 0.3, 0.7, 1.3, 2)
    pieces = []
    for wire in base.wires[:4]:
        # Arms run outward from the antenna joints. Feeders run upward.
        arm = wire.tag in (1, 2)
        refine_start = antenna if arm else source
        start = cuts if refine_start else (0,)
        end = cuts if antenna and not arm else (0,)
        bounds = (*start, *(wire.n - d for d in reversed(end)))
        origin = np.array(wire.a)
        step = (np.array(wire.b) - origin) / wire.n
        points = [tuple((origin + d * step).tolist()) for d in bounds]
        # The middle span retains its 1 m segments.
        counts = [1] * (len(points) - 1)
        counts[len(start) - 1] = wire.n - start[-1] - end[-1]
        for a, b, n in zip(points[:-1], points[1:], counts, strict=True):
            pieces.append(replace(wire, a=a, b=b, n=n))
    return replace(base, wires=(*pieces, base.wires[-1]))


def cases():
    wire = Wire(1, 101, (-10, 0, 15), (10, 0, 15), 0.001)
    yield "dipole", Model((wire,), sources=((1, 51, 1 + 0j),), f=7.1)
    yield "5cm-5-7", doublet(5, 7, spacing=0.05)
    for arm, line in ((5, 7), (10, 14), (20, 28), (51, 71), (100, 140), (201, 281)):
        yield f"10cm-{arm}-{line}", doublet(arm, line)
    # Give each tapered mesh a uniform control with the same counts per wire.
    for name, top, bottom in (
        ("antenna", True, False),
        ("source", False, True),
        ("both", True, True),
    ):
        yield f"10cm-{name}", refined(antenna=top, source=bottom)
        yield f"10cm-{name}-uniform", doublet(10 + 3 * top, 14 + 3 * (top + bottom))
    yield "10cm-offset-3m", doublet(201, 281, offset=3.0)


def far_power(plan, geometry, abc, n):
    """Integrate the squared complex rE components over cos(theta) and phi."""
    u, weights = np.polynomial.legendre.leggauss(n)
    phi = np.arange(2 * n) * pi / n
    integral = 0.0
    for cosine, weight in zip(u, weights):
        et, ep = plan.field(geometry, abc, np.arccos(cosine), phi)
        integral += weight * (et.abs().square() + ep.abs().square()).sum().item()
    return integral * (pi / n) / (2 * plan.profile.eta)


def measure(model):
    plan = Plan(model)
    geometry = plan.geometry()
    abc = plan.solve(geometry)[-1]
    current = (abc[0] + abc[2])[plan.feeds[0]].item()
    voltage = model.sources[0][2]
    z = voltage / current
    pin = (voltage * current.conjugate()).real / 2
    coarse, fine = (far_power(plan, geometry, abc, n) for n in (12, 24))
    return z.real, z.imag, 1e6 * pin, 1e6 * fine, 100 * coarse / pin, 100 * fine / pin


def deck(model, original=False):
    from experiments.reference.deck import fixed, free_records

    cards = [("GW", w.tag, w.n, *w.a, *w.b, w.radius) for w in model.wires]
    ((tag, segment, voltage),) = model.sources
    cards.extend(
        [
            ("GE", 0, 0),
            ("FR", 0, 1, 0, 0, model.f),
            ("EX", 0, tag, segment, 0, voltage.real),
            ("RP", 0, 91, 181, 1002, 0.0, 0.0, 2.0, 2.0),
            ("EN",),
        ]
    )
    lines = map(fixed, cards) if original else free_records(cards)
    return ("CE\n" + "\n".join(lines) + "\n").encode("ascii")


def reference(build, model, original):
    from compatibility.fortran import driver
    from compatibility.printed import replay
    from compatibility.reports import read_report

    data = deck(model, original)
    with TemporaryDirectory() as temp:
        if original:
            text = replay.execute(build / "printed", Path(temp), "nec", data)
        else:
            run = Path(temp) / "dx"
            text = driver.execute(build / "reference", run, driver.DX, data)
            if (run / "nec2dx.stderr").read_bytes():
                raise ValueError("Unexpected NEC2DX diagnostics")
    tables = read_report(text).tables
    ((gain, solid_angle),) = (t.rows[0] for t in tables if t.kind == "average")
    (budget,) = (t.rows for t in tables if t.kind == "power")
    if solid_angle != 4 or budget[-1][0] != 100:
        raise ValueError("Expected full sphere and lossless power budget")
    return f"{100 * gain:.4f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, help="Also run the printed/ and reference/ builds")
    build = parser.parse_args().build
    if build:
        from compatibility.printed import replay

        build = build.resolve()
        replay.verify_build(build / "printed")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "case",
            "segments",
            "R_ohm",
            "X_ohm",
            "input_uW",
            "integral_uW",
            "pct_12",
            "pct_24",
            "pct_1981",
            "pct_dx",
        ]
    )
    for name, model in cases():
        row = [name, model.n, *(f"{v:.8f}" for v in measure(model))]
        original = reference(build, model, True) if build and model.n <= 300 else ""
        dx = reference(build, model, False) if build else ""
        writer.writerow([*row, original, dx])


if __name__ == "__main__":
    main()
