"""Does one PyTorch model work with ordinary tensors and an optional CPU fill?"""

import argparse
import csv
import statistics
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np
import torch

from ..gradients.study import gradients
from ..linear_algebra.scale import rods
from ..reference.challenge import LIMITS, sample
from ..reference.engine import normrel, run
from ..reference.models import RESULTS, ROOT, corpus, dipole
from .compare import eval_case
from .native import assemble
from .repeated import repeated_rods
from .torch_op import Fused, cpu_plan
from .wire import ETA, K, Plan


def parity():
    from ..reference.probe import Probe

    probe = Probe()

    def problems():
        for name, m in corpus():
            if m.ground == 2:
                continue
            base = RESULTS if m.n < 200 else ROOT / ".build/snapshots"
            with np.load(base / (name + ".npz")) as saved:
                yield "core", name, m, dict(saved)
        for family, name, m in sample():
            probe.start()
            ref, _ = run(probe.api, m)
            ref.update(probe.arrays())
            yield family, name, m, ref

    for family, name, m, ref in problems():
        fast = m.ground == -1 and not m.ek
        p = cpu_plan(m)
        metrics = eval_case(p, ref, "legacy", tile=64)
        del metrics["seconds"]
        failures = [k for k, limit in LIMITS.items() if not metrics[k] <= limit]
        if failures:
            raise AssertionError((name, failures, metrics))
        yield dict(
            family=family,
            name=name,
            n=m.n,
            gn=m.ground,
            path="operator" if fast else "tensor",
            **metrics,
        )


def listings():
    from ..reference.pipeline import study

    yield from study(plan_factory=cpu_plan)


def derivatives():
    ref = gradients(orders=(6, "legacy"))
    fast = gradients(Fused(), orders=(6, "legacy"))
    for a, b in zip(ref, fast, strict=True):
        for k in ("objective", "order", "length", "value", "variable"):
            if a[k] != b[k]:
                raise AssertionError("Mismatched gradient definitions")
        delta = abs(b["automatic"] - a["automatic"]) / max(abs(a["automatic"]), 1e-12)
        yield dict(**b, torch_eager=a["automatic"], eager_rel=delta)


def irregular(n):
    """Break translation symmetry with different lengths and rotations about y."""
    model = rods(n)
    wires = []
    for i, w in enumerate(model.wires):
        dx = 0.25 + 0.025 * np.cos(i * 1.15)
        dz = 0.05 * np.sin(0.73 * i)
        y = w.a[1]
        wires.append(replace(w, a=(-dx, y, 0.3 - dz), b=(dx, y, 0.3 + dz)))
    return replace(model, wires=tuple(wires))


def problems():
    yield "half", dipole(), False
    yield "yagi", dict(corpus())["yagi"], False
    for n in (128, 512, 1024):
        yield "regular", rods(n), False
    yield "irregular", irregular(1024), False
    yield "irregular", irregular(512), True


def one_simulation(model, method, pattern, workers, pynec):
    start = perf_counter()
    if method == "pynec":
        out, _ = run(pynec, model, pattern)
        return dict(total_s=perf_counter() - start, fill_s=0.0, solve_s=0.0, pattern_s=0.0), out
    use_torch = method != "cpp"
    fill = {"operator": Fused(workers), "repeated": repeated_rods}.get(method)
    p = Plan(model, "cpu" if use_torch else None, fill=fill)
    g = p.geometry()
    b = p.basis(g)
    v = p.rhs(g)
    t0 = perf_counter()
    if use_torch:
        z = p.assemble(g, b, "legacy", tile=64 if model.n > 256 else None)
    else:
        z = assemble(p, g, b, "legacy", workers)
    t1 = perf_counter()
    xp = p.alg.xp
    x = xp.linalg.solve(z, v)
    t2 = perf_counter()
    abc = p.currents(g, b, x)
    cur = abc[0] + abc[2]
    accepted = 0.5 * xp.vdot(p.voltage, cur).real
    out = dict(currents=cur, impedance=p.voltage[p.feeds] / cur[p.feeds])
    t3 = perf_counter()
    if pattern:
        # Generate all 3,660 sampled fields and total gains, including the poles.
        th, ph = xp.meshgrid(
            xp.deg2rad(p.alg.arr(range(0, 181, 3))),
            xp.deg2rad(p.alg.arr(range(0, 360, 6))),
            indexing="ij",
        )
        et, ep = p.field(g, abc, th.reshape(-1), ph.reshape(-1))
        gain = 10 * xp.log10(
            xp.maximum(K * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * accepted), p.alg.arr(1e-120))
        )
        out.update(etheta=et.reshape(61, 60), ephi=ep.reshape(61, 60), gain=gain.reshape(61, 60))
    stop = perf_counter()
    # The CPU arrays are already materialized. Verification is outside timing.
    return dict(
        total_s=stop - start,
        fill_s=t1 - t0,
        solve_s=t2 - t1,
        pattern_s=stop - t3 if pattern else 0.0,
    ), {k: np.asarray(v) for k, v in out.items()}


def timings():
    import PyNEC

    for family, model, pattern in problems():
        methods = [
            ("pynec", 1, 1),
            ("cpp", 1, 1),
            ("cpp", 4, 1),
            ("tensor", 1, 1),
            ("tensor", 4, 4),
            ("operator", 1, 1),
            ("operator", 4, 1),
            ("operator", 4, 4),
        ]
        if family == "regular":
            methods.extend([("repeated", 1, 1), ("repeated", 4, 4)])
        samples = {m: [] for m in methods}
        repeat = 7 if model.n < 256 else 3
        errors = {}
        for trial in range(repeat + 1):
            # One unrecorded warm-up, then change order each repetition.
            order = methods[trial:] + methods[:trial]
            for key in order:
                method, workers, threads = key
                torch.set_num_threads(threads)
                timing, out = one_simulation(model, method, pattern, workers, PyNEC)
                if trial:
                    samples[key].append(timing)
                else:
                    if method == "pynec":
                        ref = out
                    metrics = {
                        k + "_rel": normrel(out[k], ref[k]) for k in ("currents", "impedance")
                    }
                    if pattern:
                        for k in ("etheta", "ephi"):
                            metrics[k + "_rel"] = normrel(out[k], ref[k])
                        mask = ref["gain"] > ref["gain"].max() - 60
                        metrics["gain_max_db"] = abs(out["gain"] - ref["gain"])[mask].max()
                    else:
                        metrics.update(etheta_rel="", ephi_rel="", gain_max_db="")
                    errors[key] = metrics
                if normrel(out["currents"], ref["currents"]) > 1e-5:
                    raise ValueError("Inaccurate test solve")
        for (method, workers, threads), rows in samples.items():
            medians = {k: statistics.median(r[k] for r in rows) for k in rows[0]}
            yield dict(
                family=family,
                n=model.n,
                pattern=pattern,
                method=method,
                fill_threads=workers,
                solve_threads=threads,
                trials=repeat,
                **medians,
                min_s=min(x["total_s"] for x in rows),
                max_s=max(x["total_s"] for x in rows),
                **errors[method, workers, threads],
            )


def gradient_trial(p, order, count=False):
    q = torch.ones(2, dtype=torch.float64, requires_grad=True)
    saved = 0

    def pack(v):
        nonlocal saved
        saved += v.numel() * v.element_size()
        return v

    def forward():
        g = p.geometry(starts=p.starts * q[0], ends=p.ends * q[0], radii=p.radius * q[1])
        *_, (a, _, c) = p.solve(g, order=order, tile=32)
        z = 1 / (a + c)[p.feeds[0]]
        return abs((z - 50) / (z + 50)) ** 2

    start = perf_counter()
    if count:
        with torch.autograd.graph.saved_tensors_hooks(pack, lambda x: x):
            loss = forward()
    else:
        loss = forward()
    mid = perf_counter()
    (grad,) = torch.autograd.grad(loss, q)
    end = perf_counter()
    return grad.numpy(), saved, (mid - start, end - mid, end - start)


def grad_cost():
    torch.set_num_threads(1)
    for n in [64, 256]:
        for order in [6, "legacy"]:
            for method in ["tensor", "operator"]:
                p = Plan(irregular(n), "cpu", fill=Fused() if method == "operator" else None)
                q, saved, _ = gradient_trial(p, order, True)
                if method == "tensor":
                    reference = q
                trials = [gradient_trial(p, order)[2] for _ in range(5)]
                f, b, t = map(statistics.median, zip(*trials, strict=True))
                yield dict(
                    n=n,
                    order=order,
                    method=method,
                    saved_bytes=saved,
                    scale=q[0],
                    radius=q[1],
                    gradient_rel=normrel(q, reference),
                    forward_s=f,
                    backward_s=b,
                    total_s=t,
                )


def report(study, folder):
    with (folder / f"torch_{study.__name__}.csv").open("w", newline="") as out:
        for i, r in enumerate(study()):
            if not i:
                w = csv.DictWriter(out, r.keys())
                w.writeheader()
            w.writerow(r)
            out.flush()
            if "total_s" in r:
                print(study.__name__, r["n"], r["method"], round(r["total_s"], 6), flush=True)
        print(study.__name__, i + 1, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--checks", action="store_true")
    ap.add_argument("--times", action="store_true")
    args = ap.parse_args()
    torch.set_num_threads(1)
    if args.checks or not args.times:
        report(parity, args.out)
        report(derivatives, args.out)
        report(listings, args.out)
    if args.times or not args.checks:
        report(timings, args.out)
        report(grad_cost, args.out)
