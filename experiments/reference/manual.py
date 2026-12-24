"""Printed values from Burke and Poggio's NEC-2 User's Guide, examples 1-7.
https://nec2.org/part_3/toc.html

The functions below generate individual physical cases, not original report text.
"""

import csv

import PyNEC

from ..tensor.wire import C0
from .engine import prepare
from .models import RESULTS, corpus, log_periodic_model


def slope(f, aluminum=False):
    c = PyNEC.nec_context()
    c.get_geometry().wire(1, 8, 0, 0, -0.25, 0, 0, 0.25, 1e-5, 1, 1)
    c.geometry_complete(0)
    if aluminum:
        c.ld_card(5, 0, 0, 0, 3.72e7, 0, 0)
    c.fr_card(0, 1, f, 0)
    c.ex_card(5, 0, 5, 0, 1, 0, 0, 0, 0, 0)
    return c


def box():
    c = PyNEC.nec_context()
    g = c.get_geometry()
    g.sp_card(0, 0.1, 0.05, 0.05, 0, 0, 0.01)
    g.sp_card(0, 0.05, 0.1, 0.05, 0, 90, 0.01)
    g.gx_card(0, 110)
    g.sp_card(0, 0, 0, 0.1, 90, 0, 0.04)
    g.wire(1, 4, 0, 0, 0.1, 0, 0, 0.3, 0.001, 1, 1)
    for tag, x in ((2, 0.15), (3, -0.15)):
        g.wire(tag, 2, 0, 0, 0.3, x, 0, 0.3, 0.001, 1, 1)
    c.geometry_complete(1)
    c.gn_card(1, 0, 0, 0, 0, 0, 0, 0)
    c.fr_card(0, 1, 299.8, 0)
    c.ex_card(0, 1, 1, 0, 1, 0, 0, 0, 0, 0)
    return c


def log_periodic():
    c = PyNEC.nec_context()
    g = c.get_geometry()
    model = log_periodic_model()
    counts = [wire.n for wire in model.wires]
    for wire in model.wires:
        g.wire(wire.tag, wire.n, *wire.a, *wire.b, wire.radius, 1, 1)
    c.geometry_complete(0)
    c.fr_card(0, 1, 46.29, 0)
    for i in range(1, 12):
        c.tl_card(
            i,
            counts[i - 1] // 2 + 1,
            i + 1,
            counts[i] // 2 + 1,
            -50,
            0,
            0,
            0,
            0.02 if i == 11 else 0,
            0,
        )
    c.ex_card(0, 1, 3, 0, 1, 0, 0, 0, 0, 0)
    return c


def cylinder(port):
    c = PyNEC.nec_context()
    g = c.get_geometry()
    for z in (7.3333, 0, -7.3333):
        g.sp_card(0, 10, 0, z, 0, 0, 38.4)
    g.move(0, 0, 30, 0, 0, 0, 0, 1, 0)
    for s in (1, -1):
        g.sp_card(0, 6.89, 0, 11 * s, 90 * s, 0, 44.88)
    g.generate_cylindrical_structure(0, 6)
    for s in (1, -1):
        g.sp_card(0, 0, 0, 11 * s, 90 * s, 0, 44.89)
    g.wire(1, 4, 0, 0, 11, 0, 0, 23, 0.1, 1, 1)
    g.wire(2, 5, 10, 0, 0, 27.6, 0, 0, 0.2, 1, 1)
    g.scale(0.01)
    c.geometry_complete(0)
    c.fr_card(0, 1, 465.84, 0)
    c.ex_card(0, port, 1, 0, 1, 0, 0, 0, 0, 0)
    return c


def scattering(theta, phi, pol):
    c = PyNEC.nec_context()
    g = c.get_geometry()
    for i, (n, x, p) in enumerate(
        [
            (1, 0, (6, 0, 0)),
            (6, 6, (44, 0, 0)),
            (4, 44, (68, 0, 0)),
            (6, 44, (24, 29.9, 0)),
            (6, 44, (24, -29.9, 0)),
            (2, 6, (2, 11.3, 0)),
            (2, 6, (2, -11.3, 0)),
            (2, 6, (2, 0, 10)),
        ],
        1,
    ):
        g.wire(i, n, x, 0, 0, *p, 1, 1, 1)
    c.geometry_complete(0)
    c.fr_card(0, 1, 3, 0)
    c.ex_card(1, 1, 1, 0, theta, phi, pol, 0, 0, 0)
    c.rp_card(0, 1, 1, 1, 0, 0, 0, theta, phi, 0, 0, 0, 0)
    return c


def cases():
    cases = dict(corpus())
    for name, zin in [
        ("manual1_unloaded", 82.6979 + 46.306j),
        ("manual1_loaded", 92.6979 + 41.9407j),
    ]:
        yield name, prepare(PyNEC, cases[name]), zin
    for f, z in [(200, 26.5762 - 632.06j), (250, 47.1431 - 272.372j), (300, 80.5511 + 45.7144j)]:
        yield "manual2_" + str(f), slope(f), z
    yield "manual2_al", slope(300, True), 112.430 + 65.4276j
    for name, zin in [("manual3_g1", 106.437 + 9.90578j), ("manual3_g0", 111.117 + 11.0075j)]:
        yield name, prepare(PyNEC, cases[name]), zin
    yield "manual4_box", box(), 180.727 + 217.655j
    yield "manual5_lpda", log_periodic(), 42.3249 - 0.448542j
    yield "manual6_end", cylinder(1), 17.7928 - 117.909j
    yield "manual6_side", cylinder(2), 54.9253 + 25.2715j


def measurements():
    freq = [299.8, 299.8, 200, 250, 300, 300, 30, 30, 299.8, 46.29, 465.84, 465.84]
    for (name, c, ref), (_, test, _), f in zip(cases(), cases(), freq, strict=True):
        c.xq_card(0)
        z = c.get_input_parameters(0).get_impedance()[0]
        # Counterfactual, not a proposed fix: also perturbs physical load response.
        test.fr_card(0, 1, f * C0 / 299800000, 0)
        test.xq_card(0)
        rescaled = test.get_input_parameters(0).get_impedance()[0]
        yield dict(
            name=name,
            printed_R=ref.real,
            printed_X=ref.imag,
            pynec_R=z.real,
            pynec_X=z.imag,
            delta_ohm=abs(z - ref),
            relative=abs(z - ref) / abs(ref),
            rescaled_R=rescaled.real,
            rescaled_X=rescaled.imag,
            rescaled_relative=abs(rescaled - ref) / abs(ref),
        )


def plane_waves():
    for (theta, phi, pol), printed in [((0, 0, 0), -2.98), ((90, 30, -90), -9.79)]:
        c = scattering(theta, phi, pol)
        value = float(c.get_radiation_pattern(0).get_gain()[0, 0])
        yield dict(
            theta=theta,
            phi=phi,
            polarization=pol,
            printed_db=printed,
            pynec_db=value,
            delta_db=value - printed,
        )


if __name__ == "__main__":
    for file, rows in [("manual", measurements()), ("scattering", plane_waves())]:
        with open(RESULTS / (file + ".csv"), "w") as out:
            for i, row in enumerate(rows):
                if not i:
                    writer = csv.DictWriter(out, row.keys())
                    writer.writeheader()
                writer.writerow(row)
