"""201-point impedance sweeps versus one PyNEC FR card. CPU, legacy rule, no fields."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import torch

from ..reference.engine import normrel, prepare, run
from ..reference.models import corpus, dipole
from .torch_op import wire_fill
from .wire import Plan


def models():
    for n in (21, 51, 101):
        yield f"dipole_{n}", dipole(n), 250, 0.5
    c = dict(corpus())
    yield "yagi", c["yagi"], 250, 0.5
    for key in ("horizontal_g1", "horizontal_g0"):
        yield key, c[key], 6.15, 0.01
    yield "inverted_v", c["inverted_v"], 3.3, 0.005


def reference(api, m, start, step, n):
    ctx = prepare(api, m)
    ctx.fr_card(0, n, start, step)
    ctx.xq_card(0)
    ports = [ctx.get_input_parameters(i) for i in range(n)]
    values = np.array([p.get_impedance()[0] for p in ports])
    frequencies = np.array([p.get_frequency() for p in ports])
    return values, frequencies


def offsets(p, g, basis, order, tile, loads):
    """One straight, constant-radius wire. A ground image requires constant height."""
    if (
        len(p.m.wires) != 1
        or p.m.ek
        or loads is not None
        or g.center.ndim != 3
        or (
            p.m.ground != -1
            and (p.m.wires[0].a[2] != p.m.wires[0].b[2] or torch.any(g.direction[..., 2] != 0))
        )
    ):
        raise ValueError("Offset sweep requires a uniform wire, horizontal over ground")
    # In this sweep only frequency changes. Translating source and observer
    # by one segment leaves their difference (also to the image) unchanged.
    boundary = p.idx[[0, -1]]
    edge = p.interactions(g, boundary, order)
    if p.m.ground != -1:
        other = p.interactions(g, boundary, order, image=True)
        edge = tuple(a + b for a, b in zip(edge, other, strict=True))
    kernels = [torch.cat((x[..., 1, :-1], x[..., 0, :]), -1) for x in edge]
    # Apply each column's end-dependent basis. Do not copy a final matrix row.
    result = 0
    for j, *weights in basis:
        pick = j[None, :] - p.idx[:, None] + p.n - 1
        for kernel, w in zip(kernels, weights, strict=True):
            result = result + kernel[..., pick] * w[..., None, :]
    return result


def operator(workers):
    """Vectorize surrounding operations. Dispatch one compiled fill per frequency."""

    def fill(p, g, basis, order, tile, loads):
        if p.m.ground != -1 or p.m.ek or loads is not None or order != "legacy":
            raise ValueError("Unloaded ordinary free-space wires only")
        segments = torch.cat(
            (g.center, g.direction.expand_as(g.center), g.length[..., None], g.radius[..., None]),
            dim=-1,
        )
        source = torch.stack([entry[0] for entry in basis])
        weights = torch.stack([torch.stack(entry[1:], -1) for entry in basis], dim=1)
        return torch.stack(
            [
                wire_fill(seg, source, w, 0, workers)
                for seg, w in zip(segments, weights, strict=True)
            ]
        )

    return fill


def tensor_sweep(m, start, step, n, method, threads, batch):
    if len(m.sources) != 1:
        raise ValueError("The frequency timing experiment expects a single voltage source")
    fill = {"offsets": offsets, "operator": operator(threads), "tensor": None}[method]
    plan = Plan(m, "cpu", fill=fill)
    hz = (start + step * torch.arange(n, dtype=torch.float64)) * 1e6
    result = []
    for part in hz.split(batch):
        g = plan.geometry(frequency=part)
        _, _, _, (a, _, c) = plan.solve(g, order="legacy")
        result.append(plan.voltage[plan.feeds[0]] / (a + c)[:, plan.feeds[0]])
    return torch.cat(result).numpy().copy(), hz.numpy().copy()


@torch.inference_mode()
def compare(name, model, start, step, n=201):
    import PyNEC

    methods = [("pynec_fr", 1)]
    for kind in ("tensor", "offsets", "operator"):
        if kind == "offsets" and len(model.wires) != 1:
            continue
        if kind == "operator" and model.ground != -1:
            continue
        methods.extend(((kind, 1), (kind, 4)))
    times = {key: [] for key in methods}
    errors = {key: np.zeros(3) for key in methods}
    grid = (start + step * np.arange(n)) * 1e6
    # Validate the API's FR-card ordering and values against separate contexts.
    base = np.array([run(PyNEC, replace(model, f=f / 1e6), False)[0]["impedance"][0] for f in grid])
    # Every path occupies each trial position exactly once.
    for trial in range(-1, len(methods)):
        shift = max(0, trial)
        for key in methods[shift:] + methods[:shift]:
            kind, count = key
            torch.set_num_threads(count)
            width = 16 if kind == "tensor" else 64
            t0 = perf_counter()
            if kind == "pynec_fr":
                ports, hz = reference(PyNEC, model, start, step, n)
            else:
                ports, hz = tensor_sweep(model, start, step, n, kind, count, width)
            elapsed = perf_counter() - t0
            if trial >= 0:
                times[key].append(elapsed)
            diff = np.abs(ports - base)
            e = (normrel(ports, base), (diff / abs(base)).max(), abs(hz - grid).max())
            if not (e[0] < 1e-5 and e[1] < 1e-4 and e[2] < 1e-3):
                raise ArithmeticError((name, key, e))
            errors[key] = np.maximum(errors[key], e)
    for (kind, count), durations in times.items():
        e, worst, delta = errors[kind, count]
        seconds = median(durations)
        yield dict(
            name=name,
            segments=model.n,
            start_mhz=start,
            step_mhz=step,
            frequencies=n,
            method=kind,
            threads=count,
            batch={"pynec_fr": n, "tensor": 16}.get(kind, 64),
            repeats=len(durations),
            median_s=seconds,
            min_s=min(durations),
            max_s=max(durations),
            port_rel=e,
            max_relative=worst,
            hz_max_abs=delta,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("research/frequency.csv"))
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    if args.quick and args.out == parser.get_default("out"):
        parser.error("Use a separate --out for a quick run")
    with args.out.open("w", newline="") as file:
        writer = None
        for spec in models():
            for row in compare(*spec, n=5 if args.quick else 201):
                if writer is None:
                    writer = csv.DictWriter(file, row.keys())
                    writer.writeheader()
                writer.writerow(row)
                file.flush()
                print(
                    row["name"],
                    row["method"],
                    row["threads"],
                    round(row["median_s"] * 1e3, 2),
                    f"{row['max_relative']:.2e}",
                    flush=True,
                )
