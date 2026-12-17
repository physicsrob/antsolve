"""Gradient checks and two small optimizations on fixed-topology public models."""

import csv
from dataclasses import replace
from math import pi

import numpy as np
import torch

from ..reference.models import RESULTS, corpus, dipole
from ..tensor.wire import ETA, K, Plan


def write(name, rows):
    with open(RESULTS / (name + ".csv"), "w") as f:
        for i, row in enumerate(rows):
            if i == 0:
                writer = csv.DictWriter(f, row.keys())
                writer.writeheader()
            writer.writerow(row)


def var(data):
    return torch.tensor(data, dtype=torch.float64, requires_grad=True)


def state(p, g, source, order, loads=None, adjoint=False):
    basis = p.basis(g)
    z = p.assemble(g, basis, order=order, loads=loads)
    b = p.rhs(g, source)
    if adjoint:
        with torch.no_grad():
            lu, piv = torch.linalg.lu_factor(z)
            coeff = torch.linalg.lu_solve(lu, piv, b[:, None])[:, 0]
        coeff.requires_grad_()

        def backward(loss, params):
            # Direct objective term + Re[lambda^H (db - dZ x)].
            (grad,) = torch.autograd.grad(loss, coeff, retain_graph=True)
            dual = torch.linalg.lu_solve(lu, piv, grad[:, None], adjoint=True)[:, 0]
            correction = torch.vdot(dual, b - z @ coeff.detach()).real
            return torch.autograd.grad(loss + correction, params)[0]
    else:
        coeff = torch.linalg.solve(z, b)

        def backward(loss, params):
            return torch.autograd.grad(loss, params)[0]

    abc = p.currents(g, basis, coeff)
    return abc, backward


def reflection(z):
    return abs((z - 50) / (z + 50)) ** 2


def axial_geometry(p, length, radius):
    return p.geometry(
        starts=p.starts * length / 0.5, ends=p.ends * length / 0.5, radii=p.radius * radius / 0.001
    )


def simple(p, q, order, objective, adjoint):
    length, radius = q
    g = axial_geometry(p, length, radius)
    (a, _, c), grad = state(p, g, p.voltage, order, adjoint=adjoint)
    z = 1 / (a + c)[p.feeds[0]]
    return {"R": z.real, "X": z.imag, "mismatch": reflection(z)}[objective], grad


def broadside(p, g, abc, source):
    a, _, c = abc
    power = 0.5 * torch.vdot(source, a + c).real
    et, ep = p.field(g, abc, p.alg.arr([pi / 2]), p.alg.arr([0.0]))
    return K * (abs(et[0]) ** 2 + abs(ep[0]) ** 2) / (ETA * power)


def two_port(p, q, order, objective, adjoint):
    spacing, resistance, reactance, amp, angle = q
    direction = p.alg.arr([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    shift = (spacing - 0.2) * direction
    g = p.geometry(starts=p.starts + shift, ends=p.ends + shift)
    dv = p.alg.arr(np.arange(p.n) == p.feeds[1])
    v = p.voltage + dv * (amp * torch.exp(1j * angle) - 1j)
    loads = (resistance + 1j * reactance) * (p.idx == p.feeds[1])
    abc, grad = state(p, g, v, order, loads, adjoint)
    return broadside(p, g, abc, v), grad


def gradients(fill=None, orders=(6, "legacy", "moment")):
    cases = [
        (
            simple,
            Plan(dipole(), device="cpu", fill=fill),
            [length, 0.001],
            ["length", "radius"],
            ["R", "X", "mismatch"],
        )
        for length in (0.40, 0.475, 0.50, 0.60)
    ]
    cases.append(
        (
            two_port,
            Plan(dict(corpus())["phased"], device="cpu", fill=fill),
            [0.2, 10.0, 5.0, 0.8, 0.9],
            ["spacing", "resistance", "reactance", "amplitude", "phase"],
            ["forward_gain_linear"],
        )
    )
    for func, p, values, labels, objectives in cases:
        for order in orders:
            for obj in objectives:
                grads = []
                for adj in [False, True]:
                    q = var(values)
                    loss, back = func(p, q, order, obj, adj)
                    grads.append(back(loss, q).detach().numpy())
                direct, dual = grads
                for i, label in enumerate(labels):

                    def fd(relative_step):
                        with torch.no_grad():
                            delta = torch.zeros_like(q)
                            delta[i] = relative_step * values[i]
                            a = func(p, q + delta, order, obj, False)[0]
                            b = func(p, q - delta, order, obj, False)[0]
                            return float((a - b) / (2 * delta[i]))

                    coarse = fd(1e-4)
                    fine = fd(1e-5)
                    finer = fd(1e-6)

                    def rel(x):
                        return abs(x - direct[i]) / max(abs(direct[i]), 1e-12)

                    yield dict(
                        objective=obj,
                        order=order,
                        length=values[0] if func == simple else "",
                        variable=label,
                        value=values[i],
                        automatic=direct[i],
                        adjoint=dual[i],
                        central_4=coarse,
                        central_5=fine,
                        central_6=finer,
                        adj_rel=rel(dual[i]),
                        fd4_rel=rel(coarse),
                        fd5_rel=rel(fine),
                        fd6_rel=rel(finer),
                    )


def optimize():
    import PyNEC

    from ..reference.engine import run

    for example in ("dipole", "yagi"):
        single = example == "dipole"
        p = Plan(dipole() if single else dict(corpus())["yagi"], device="cpu", kh=None)
        q = var([0.0] if single else [0.0] * 5)

        def variables():
            bounded = torch.tanh(q)
            if single:
                return 0.55 + 0.12 * bounded, p.alg.arr([0.0])
            lengths = p.alg.arr([0.52, 0.49, 0.45]) + 0.045 * bounded[:3]
            gaps = 0.2 + 0.1 * bounded[3:]
            return lengths, torch.stack([0 * gaps[0], gaps[0], gaps.sum()])

        def evaluate():
            lengths, x = variables()
            a = torch.stack([x, x * 0, -lengths / 2], -1)
            b = torch.stack([x, x * 0, lengths / 2], -1)
            g = p.geometry(starts=a, ends=b)
            abc, _ = state(p, g, p.voltage, 6)
            z = 1 / (abc[0] + abc[2])[p.feeds[0]]
            gain = broadside(p, g, abc, p.voltage)
            loss = reflection(z) if single else -torch.log(gain * (1 - reflection(z)))
            return loss, z, gain

        history = []

        def record():
            with torch.no_grad():
                loss, z, gain = evaluate()
                lengths, positions = variables()
                model = replace(
                    p.m,
                    wires=tuple(
                        replace(
                            w,
                            a=(float(x), 0, -float(length) / 2),
                            b=(float(x), 0, float(length) / 2),
                        )
                        for w, length, x in zip(p.m.wires, lengths, positions)
                    ),
                )
                reference, _ = run(PyNEC, model)
                zr = reference["impedance"][0]
                gr = reference["gain"][30, 0]
                return dict(
                    example=example,
                    evaluations=len(history),
                    lengths_m=" ".join(f"{float(length):.12g}" for length in lengths),
                    centers_m=" ".join(f"{float(x):.12g}" for x in positions),
                    objective=float(loss),
                    R=float(z.real),
                    X=float(z.imag),
                    gain_dbi=float(10 * torch.log10(gain)),
                    pynec_R=zr.real,
                    pynec_X=zr.imag,
                    pynec_mismatch=reflection(zr),
                    pynec_gain_dbi=gr,
                    pynec_realized_dbi=gr + 10 * np.log10(1 - reflection(zr)),
                )

        yield record()
        opt = torch.optim.LBFGS(
            [q], max_iter=50, line_search_fn="strong_wolfe", tolerance_change=1e-11
        )

        def closure():
            opt.zero_grad()
            loss, *_ = evaluate()
            loss.backward()
            history.append(float(loss.detach()))
            return loss

        opt.step(closure)
        yield record()


if __name__ == "__main__":
    write("gradients", gradients())
    write("optimization", optimize())
