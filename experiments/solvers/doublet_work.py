"""Reproduce the NEC-2 example and the basis plot in docs/how-it-works.md.

Run from the checkout with python -m experiments.solvers.doublet_work.
The fixture in mesh.fixtures has a different spacing and segment count.
Always read the actual 50 mm, 25-segment deck here.
"""

from dataclasses import replace
from pathlib import Path
from xml.etree import ElementTree

import numpy as np

from compatibility.validation.ladder import measure
from compatibility.validation.mesh.subdivision import _split
from compatibility.validation.mesh.theory import E_SCALE, K, account, dyadic
from antsolve import parse_program
from antsolve.kernels import Plan

ROOT = Path(__file__).resolve().parents[2]
DECK = ROOT / "compatibility/validation/evidence/doublet.nec"


def basis(plan, geometry):
    """Third segment of the right arm. Scale just this shape to unit peak."""
    pieces = {}
    for segment, a, b, c in plan.basis(geometry):
        j = int(segment[7])
        phase = np.linspace(-0.5, 0.5, 21) * K * float(geometry.length[j])
        pieces[j] = float(a[7]) + float(b[7]) * np.sin(phase) + float(c[7]) * np.cos(phase)
    assert sorted(pieces) == [6, 7, 8]
    for j in (6, 7):
        np.testing.assert_allclose(pieces[j][-1], pieces[j + 1][0], atol=1e-14)
    f = np.concatenate((pieces[6][:-1], pieces[7][:-1], pieces[8])) / pieces[7][10]
    np.testing.assert_allclose(f, f[::-1], atol=1e-14)
    np.testing.assert_allclose(f[[0, -1]], 0, atol=1e-14)
    return f


def check_figure(f):
    """The normalised shape spans three equal widths, from ordinate 250 up to 94."""
    drawing = ElementTree.parse(ROOT / "docs/figures/how-it-works.svg")
    curve = drawing.find(".//*[@id='shape']")
    xy = np.fromstring(curve.attrib["points"].replace(",", " "), sep=" ").reshape(-1, 2)
    np.testing.assert_allclose(xy[:, 0], np.linspace(468, 852, len(f)), atol=0.05, rtol=0)
    np.testing.assert_allclose(xy[:, 1], 250 - 156 * f, atol=0.005, rtol=0)


def arm(geometry, abc, distance_m, order):
    """Continue the ordinary thin-wire field along the first 2 m of the right arm."""
    # The independent quadrature takes one receiver per segment, using its radius.
    points = geometry.center.numpy().copy()
    direction = geometry.direction[5].numpy()
    start_offset = geometry.length[5].item() / 2
    points[5] += (distance_m / geometry.wavelength.item() - start_offset) * direction
    field = dyadic(geometry, abc, points, order, centers=True)[5].sum(axis=0)
    return abs(E_SCALE * (field @ direction))


def split_pair(model, tags, index):
    """Bisect one segment on each side, preserving the 50 mm drive and every joint."""
    wires = []
    for wire in model.wires:
        counts = [1] * wire.n
        if wire.tag in tags:
            counts[index] = 2
        wires.extend(_split(wire, counts))
    assert sum(w.n for w in wires) == 27
    assert wires[-1] == model.wires[-1]
    return replace(model, wires=tuple(wires))


def main():
    (job,) = parse_program(DECK.read_bytes(), dialect="free").executions
    plan = Plan(job.model)
    g = plan.geometry()
    matrix, rhs, coefficients, abc = plan.solve(g)
    assert matrix.shape == (25, 25)
    assert abs((matrix @ coefficients - rhs).numpy()).max() < 1e-10
    np.testing.assert_allclose(rhs.numpy(), [0.0] * 24 + [-20.0], atol=1e-12)
    f = basis(plan, g)
    check_figure(f)
    print("Shape at the three segment centres", f[10::20])

    low, _, v_low = account(plan, g, abc, 16)
    high, _, v = account(plan, g, abc, 32)
    # Each signed term is in watts. Compare absolute errors even near a null.
    np.testing.assert_allclose(v_low, v, atol=1e-10, rtol=0)
    np.testing.assert_allclose(list(low.values()), list(high.values()), atol=1e-10, rtol=0)
    assert abs(high["closure_W"]) < 1e-12
    first = v[0] + v[5]
    print(f"First arm segments {first * 1e6:+.6f} µW")
    print(f"Other passive segments {(high['variation_passive_W'] - first) * 1e6:+.6f} µW")
    print(f"Driven segment {high['variation_drive_W'] * 1e6:+.6f} µW")
    print(f"All other terms {(high['far_W'] - high['accepted_W'] - v.sum()) * 1e6:+.6f} µW")
    for x in (0.1, 1.0):
        e1, e2 = (arm(g, abc, x, order) for order in (24, 32))
        np.testing.assert_allclose(e1, e2, atol=1e-8, rtol=0)
        print(f"Axial field magnitude {x:g} m from the bend {e2:.6g} V/m")

    print("Bisection                accepted µW  radiated µW  ratio")
    for name, tags, index in (
        ("None", (), 0),
        ("Arms at the bends", (1, 2), 0),
        ("Arms at the tips", (1, 2), -1),
        ("Feeder at the bends", (3, 4), -1),
        ("Feeder at the drive", (3, 4), 0),
    ):
        model = split_pair(job.model, tags, index) if tags else job.model
        _, _, pin, pout, coarse, fine = measure(model)
        assert abs(fine - coarse) < 1e-6
        if not tags:
            # Independent direct angular integral and package far-field routine.
            np.testing.assert_allclose(
                [pin, pout], [high["accepted_W"] * 1e6, high["far_W"] * 1e6], atol=1e-6, rtol=0
            )
        print(f"{name:23}  {pin:10.4f}  {pout:11.4f}  {fine:.4f}%")


if __name__ == "__main__":
    main()
