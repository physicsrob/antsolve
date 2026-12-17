"""Test the fixed topology batch path on a smooth worst-frequency objective."""

import csv

import numpy as np
import torch

from ..reference.models import RESULTS, F, Model, Wire, corpus
from ..tensor.wire import ETA, K, Plan
from .recheck import evaluate, reflection


def design(name):
    torch.set_num_threads(1)
    single = name == "dipole"
    m = dict(corpus())["half" if single else "yagi"]
    p = Plan(m, "cpu", kh=None)
    arr = p.alg.arr
    freq = arr(np.linspace(0.9, 1.1, 11) * F * 1e6)
    q = torch.zeros(1 if single else 5, dtype=torch.float64, requires_grad=True)

    def dimensions():
        t = torch.tanh(q)
        if single:
            return 0.55 + 0.12 * t, arr([0.0])
        length = arr([0.52, 0.49, 0.45]) + 0.045 * t[:3]
        gaps = 0.2 + 0.1 * t[3:]
        return length, torch.stack((gaps[0] * 0, gaps[0], gaps.sum()))

    def values():
        length, pos = dimensions()
        a = torch.stack((pos, 0 * pos, -length / 2), -1)
        b = torch.stack((pos, 0 * pos, length / 2), -1)
        g = p.geometry(frequency=freq, starts=a, ends=b)
        _, _, _, abc = p.solve(g, order=6)
        current = (abc[0] + abc[2])[:, p.feeds[0]]
        z = 1 / current
        miss = reflection(z)
        if single:
            return miss
        et, ep = p.field(g, abc, arr([np.pi / 2]), arr([0.0]))
        gain = K * (abs(et[:, 0]) ** 2 + abs(ep[:, 0]) ** 2) / (ETA * 0.5 * current.real)
        return -10 * torch.log10(gain * (1 - miss))

    count = 0
    opt = torch.optim.LBFGS(
        [q], max_iter=80, max_eval=110, tolerance_change=1e-12, line_search_fn="strong_wolfe"
    )
    temperature = 0.01 if single else 0.25

    def objective():
        return temperature * torch.logsumexp(values() / temperature, dim=0)

    def closure():
        nonlocal count
        opt.zero_grad()
        loss = objective()
        loss.backward()
        count += 1
        return loss

    opt.step(closure)
    with torch.no_grad():
        lengths, pos = (a.numpy() for a in dimensions())
        predicted = values().numpy()
    if not np.all(np.isfinite(predicted)):
        raise ArithmeticError("Non-finite objective")
    return count, lengths, pos, predicted


def verify():
    for name in ("dipole", "yagi"):
        count, lengths, pos, expected = design(name)
        print(name, count, lengths, pos, expected, flush=True)
        for mesh in [21, 81]:
            wires = tuple(
                Wire(i + 1, mesh, (x, 0.0, -length / 2), (x, 0.0, length / 2))
                for i, (x, length) in enumerate(zip(pos, lengths, strict=True))
            )
            for index, f in enumerate(np.linspace(0.9, 1.1, 101) * F):
                model = Model(wires, ((1 if name == "dipole" else 2, mesh // 2 + 1, 1.0),), f=f)
                z, g = evaluate(model)
                miss = reflection(z)
                realized = g + 10 * np.log10(1 - miss)
                score = miss if name == "dipole" else -realized
                diff = abs(score - expected[index // 10]) if index % 10 == 0 else ""
                yield dict(
                    example=name,
                    evaluations=count,
                    lengths_m=" ".join(map(str, lengths)),
                    centers_m=" ".join(map(str, pos)),
                    n=mesh,
                    index=index,
                    frequency_mhz=f,
                    training=index % 10 == 0,
                    mismatch=miss,
                    gain_dbi=g,
                    realized_dbi=realized,
                    objective_delta=diff,
                )


if __name__ == "__main__":
    with (RESULTS / "band.csv").open("w") as f:
        for i, row in enumerate(verify()):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
