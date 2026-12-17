"""A fixed 12-element array with a variable end termination and an RP cut.

Compare against a live context that can reuse the operator across TL updates.
Include the expensive preparation of all terminal responses in the cold batch.
"""

import csv
from statistics import median
from time import perf_counter

import numpy as np

from ..reference.models import RESULTS
from ..reference.networks import cases, setup
from ..tensor.wire import ETA


def baseline(conductances, model, cards, reuse):
    from dataclasses import replace

    import PyNEC

    from ..reference.engine import prepare

    z, wire, et, ep, gain = [], [], [], [], []
    for k, value in enumerate(conductances):
        first = not k or not reuse
        if first:
            ctx = prepare(PyNEC, replace(model, sources=()))
        for i, (_, *params) in enumerate(cards):
            if i == len(cards) - 1:
                params[-2] = value
            ctx.tl_card(*params)
        if first:
            ctx.ex_card(0, 1, 3, 0, 1, 0, 0, 0, 0, 0)
        ctx.rp_card(0, 37, 1, 0, 0, 0, 0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0)
        index = k if reuse else 0
        pat = ctx.get_radiation_pattern(index)
        z.append(ctx.get_input_parameters(index).get_impedance()[0])
        wire.append(ctx.get_structure_currents(index).get_current().copy())
        et.append(pat.get_e_theta().ravel().copy())
        ep.append(pat.get_e_phi().ravel().copy())
        gain.append(pat.get_gain().ravel().copy())
    return tuple(np.asarray(a) for a in (z, wire, et, ep, gain))


def prepare_cut(model, cards):
    ports, drive, net = setup(model, cards)
    if len(drive) != 1 or drive[0] != 1 or len(net) != 12:
        raise ValueError("Expected example 5")
    net[-1, -1] -= cards[-1][-2]  # replace the nominal 0.02 S termination
    y = net + ports.admittance
    a, _, c = ports.current_columns
    theta = np.deg2rad(np.arange(37) * 5)
    fields = ports.plan.field(ports.geometry, ports.current_columns, theta, np.zeros_like(theta))
    return y, a + c, *fields


def batch(conductances, data):
    y, columns, theta, phi = data
    if not np.isfinite(conductances).all() or np.any(conductances < 0):
        raise ValueError("Expected real nonnegative conductances")
    v = np.ones((len(conductances), len(y)), complex)
    matrices = np.broadcast_to(y[1:, 1:], (len(v), len(y) - 1, len(y) - 1)).copy()
    matrices[:, -1, -1] += conductances
    v[:, 1:] = np.linalg.solve(matrices, -y[1:, :1])[..., 0]
    net = v @ y.T
    net[:, -1] += conductances * v[:, -1]
    if not np.all(np.linalg.norm(net[:, 1:], axis=1) <= 1e-10 * abs(net[:, 0])):
        raise ArithmeticError("Excessive circuit residual")
    et, ep = v @ theta, v @ phi
    pin = 0.5 * net[:, 0].real
    if np.any(pin <= 0):
        raise ArithmeticError("Nonpositive power")
    gain = 10 * np.log10(
        np.maximum(1e-120, 2 * np.pi * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * pin[:, None]))
    )
    return 1 / net[:, 0], v @ columns, et, ep, gain


def compare(a, b):
    def worst(x, y):
        return np.max(np.linalg.norm(x - y, axis=-1) / np.linalg.norm(y, axis=-1))

    keep = b[-1] > b[-1].max(axis=1, keepdims=True) - 60
    return dict(
        port_rel=max(abs(a[0] / b[0] - 1)),
        current_rel=worst(a[1], b[1]),
        field_rel=worst(np.hstack(a[2:4]), np.hstack(b[2:4])),
        gain_max_db=max(abs(a[-1][keep] - b[-1][keep])),
    )


def study():
    import PyNEC  # noqa: F401

    _, job, cards = next(cases())
    data = prepare_cut(job, cards)
    for n in (1, 5, 25, 101):
        g = np.array([0.02]) if n == 1 else 1 / np.geomspace(5.0, 500.0, n)
        actions = {
            "fresh_context": lambda: baseline(g, job, cards, False),
            "same_context": lambda: baseline(g, job, cards, True),
            "include_setup": lambda: batch(g, prepare_cut(job, cards)),
            "prepared": lambda: batch(g, data),
        }
        # Rotate order over the timed trials after a full warm-up of each path.
        ref = actions["fresh_context"]()
        for run in actions.values():
            run()
        times = {k: [] for k in actions}
        values = {}
        for k in range(8):
            keys = list(actions)
            start = k % len(keys)
            for key in keys[start:] + keys[:start]:
                t = perf_counter()
                values[key] = actions[key]()
                times[key].append(perf_counter() - t)
        for key in actions:
            yield dict(
                cases=n,
                method=key,
                trials=len(times[key]),
                seconds=median(times[key]),
                **compare(values[key], ref),
            )


if __name__ == "__main__":
    data = list(study())
    with (RESULTS / "circuit.csv").open("w") as f:
        writer = csv.DictWriter(f, data[0])
        writer.writeheader()
        writer.writerows(data)
    for r in data:
        print(r["cases"], r["method"], r["seconds"], r["gain_max_db"])
