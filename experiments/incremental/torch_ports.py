"""Reusable PyTorch terminal responses, checked against the PyNEC API."""

import csv
from statistics import median
from time import perf_counter

import numpy as np
import torch

from ..reference.engine import normrel
from ..reference.models import RESULTS
from ..reference.networks import BASE, cases, read, reference, topology
from ..tensor.responses import Responses
from ..tensor.torch_op import cpu_plan
from .circuit import baseline, compare


def prepare(model, cards, accelerate):
    plan = cpu_plan(model, accelerate=accelerate)
    segments, drive, edges = topology(model, cards)
    ports = Responses(plan, segments)
    return ports, plan.alg.arr(drive, "complex128"), ports.circuit(edges)


def networks():
    for name, _, _ in cases():
        for style in ("free", "fixed"):
            job, cards = read((BASE / style / (name + ".nec")).read_text(), style)
            z, power, current, field, gain = reference(job, cards)
            nt = 61 if job.ground == -1 else 31
            th = np.deg2rad(np.tile(np.arange(nt) * 3, 60))
            ph = np.deg2rad(np.repeat(np.arange(60) * 6, nt))
            for mode in (False, True):
                ports, v, net = prepare(job, cards, mode)
                r = ports.solve(v, net)
                et, ep, out = ports.observe(th, ph)(r)
                keep = gain > gain.max() - 60
                yield dict(
                    name=name,
                    style=style,
                    accelerate=mode,
                    path="operator" if ports.plan.fill else "tensor",
                    port_rel=normrel(r.impedance.numpy(), z),
                    input_rel=abs(r.power.item() / power - 1),
                    current_rel=normrel(r.wire_current.numpy(), current),
                    field_rel=normrel(torch.stack((et, ep)).numpy(), field),
                    gain_max_db=abs(gain[keep] - out.numpy()[keep]).max(),
                    circuit_loss_W=r.circuit_loss.item(),
                    kcl_rel=r.kcl_error.item(),
                )


def cut(job, cards, accelerate):
    ports, v, network = prepare(job, cards, accelerate)
    if len(ports.segments) != 12 or v.shape != (1,) or v.item() != 1:
        raise ValueError("Expected example 5")
    theta = torch.deg2rad(torch.arange(37, dtype=torch.float64) * 5)
    observation = ports.observe(theta, torch.zeros_like(theta))
    load = torch.zeros_like(network)
    load[-1, -1] = 1
    other = network - cards[-1][-2] * load

    def terminate(g):
        solution = ports.solve(v, other + g[..., None, None] * load)
        et, ep, gain = observation(solution)
        return solution.impedance[..., 0], solution.wire_current, et, ep, gain

    return terminate


def slopes():
    _, job, cards = next(cases())
    terminate = cut(job, cards, True)
    # A geometry-independent control. Differentiate resistance across a batch
    # and perturb the same loads separately through the original library.
    ohms = torch.tensor([5.0, 50.0, 500.0], dtype=torch.float64, requires_grad=True)
    z, *_, gain = terminate(1 / ohms)
    h = 1e-5
    arrays = [baseline(1 / (ohms.detach().numpy() * q), job, cards, False) for q in (1 - h, 1 + h)]
    for kind, value, refs in [
        ("R", z.real, [a[0].real for a in arrays]),
        ("X", z.imag, [a[0].imag for a in arrays]),
        ("dBi", gain[:, 18], [a[-1][:, 18] for a in arrays]),
    ]:
        (grad,) = torch.autograd.grad(value.sum(), ohms, retain_graph=True)
        central = (refs[1] - refs[0]) / (2 * h * ohms.detach().numpy())
        for r, expected, actual in zip(ohms.detach().tolist(), central, grad.tolist(), strict=True):
            yield dict(
                ohms=r,
                objective=kind,
                automatic=actual,
                pynec_central=expected,
                absolute=abs(expected - actual),
                relative=abs(expected - actual) / max(1e-12, abs(expected)),
            )


def circuit():
    _, job, cards = next(cases())
    evaluate = cut(job, cards, True)
    for count in (1, 5, 25, 101):
        g = np.array([0.02]) if count == 1 else 1 / np.geomspace(5.0, 500.0, count)
        conductances = torch.from_numpy(g)
        ref = baseline(g, job, cards, False)
        actions = {
            "same_context": lambda: baseline(g, job, cards, True),
            "tensor": lambda: cut(job, cards, False)(conductances),
            "operator": lambda: cut(job, cards, True)(conductances),
            "prepared": lambda: evaluate(conductances),
        }
        samples = {k: [] for k in actions}
        values = {}
        for fn in actions.values():
            fn()
        for trial in range(8):
            keys = list(actions)
            start = trial % len(keys)
            for key in keys[start:] + keys[:start]:
                then = perf_counter()
                result = actions[key]()
                samples[key].append(perf_counter() - then)
                values[key] = tuple(np.asarray(x) for x in result)
        for key in actions:
            yield dict(
                cases=count,
                method=key,
                trials=len(samples[key]),
                seconds=median(samples[key]),
                **compare(values[key], ref),
            )


if __name__ == "__main__":
    torch.set_num_threads(1)
    for fn in (networks, circuit, slopes):
        with (RESULTS / ("torch_" + fn.__name__ + ".csv")).open("w", newline="") as out:
            for i, r in enumerate(fn()):
                if not i:
                    writer = csv.DictWriter(out, r.keys())
                    writer.writeheader()
                writer.writerow(r)
            print(fn.__name__, i + 1, flush=True)
