"""Warm CPU performance on every supported core problem, including ordinary small jobs.

Run after building .build/fused.so. The solver receives an in-memory description.
Every run creates a new model context or plan. Time identical host-visible results.
"""

import argparse
import csv
import statistics
from pathlib import Path
from time import perf_counter

import numpy as np
import torch

from ..reference.engine import normrel, run
from ..reference.models import corpus
from .torch_op import cpu_plan
from .wire import ETA, K


def tensor_result(model, pattern, workers, accelerate):
    p = cpu_plan(model, workers=workers, accelerate=accelerate)
    g = p.geometry()
    _, _, _, abc = p.solve(g, order="legacy", tile=64 if p.n > 256 else None)
    current = abc[0] + abc[2]
    port = current[p.feeds]
    v = p.voltage[p.feeds]
    power = 0.5 * (v * port.conj()).real
    out = dict(currents=current, impedance=v / port, input_power=power)
    if pattern:
        nt = 61 if model.ground == -1 else 31
        theta = torch.deg2rad(torch.arange(nt, dtype=torch.float64) * 3)
        phi = torch.deg2rad(torch.arange(60, dtype=torch.float64) * 6)
        th, ph = (axis.flatten() for axis in torch.meshgrid(theta, phi, indexing="ij"))
        # Limit field temporaries to about 256k directions x segments per tile.
        block = max(1, 262144 // p.n)
        chunks = [
            p.field(g, abc, th[i : i + block], ph[i : i + block]) for i in range(0, len(th), block)
        ]
        et, ep = (torch.cat(parts).reshape(nt, 60) for parts in zip(*chunks, strict=True))
        intensity = K * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * power.sum())
        gain = 10 * torch.log10(intensity.clamp_min(1e-120))
        out.update(
            etheta=et,
            ephi=ep,
            gain=gain,
            sky_fraction=torch.trapezoid((10 ** (gain / 10)).mean(1) * torch.sin(theta), theta) / 2,
        )
    return {k: x.numpy().copy() for k, x in out.items()}


def verify(actual, ref):
    metrics = {}
    for key in ("currents", "impedance", "input_power"):
        if actual[key].shape != ref[key].shape:
            raise AssertionError((key, actual[key].shape, ref[key].shape))
        metrics[key + "_rel"] = normrel(actual[key], ref[key])
    if "gain" in ref:

        def fields(r):
            return np.stack((r["etheta"], r["ephi"]))

        metrics["field_rel"] = normrel(fields(actual), fields(ref))
        mask = ref["gain"] > ref["gain"].max() - 60
        metrics["gain_max_db"] = np.abs(ref["gain"] - actual["gain"])[mask].max()
        metrics["sky_abs"] = abs(float(actual["sky_fraction"]) - ref["sky_fraction"])
    for key, result in metrics.items():
        if not 0 <= result <= (0.01 if key == "gain_max_db" else 1e-5):
            raise ArithmeticError((key, result))
    return metrics


@torch.inference_mode()
def measure(name, model, pattern):
    import PyNEC

    methods = [("pynec", 1), ("tensor", 1), ("tensor", 4)]
    if model.ground == -1 and not model.ek:
        methods += [("operator", 1), ("operator", 4)]
    # Cyclic rotation balances trial order. All methods run once before timing.
    samples = {key: [] for key in methods}
    errors = {key: {} for key in methods}
    repeats = len(methods) * (1 if model.n > 256 else 2)
    for k in range(-1, repeats):
        offset = max(0, k) % len(methods)
        order = methods[offset:] + methods[:offset]
        for key in order:
            method, threads = key
            torch.set_num_threads(threads)
            start = perf_counter()
            if method == "pynec":
                answer, _ = run(PyNEC, model, pattern)
            else:
                answer = tensor_result(model, pattern, threads, method == "operator")
            elapsed = perf_counter() - start
            if method == "pynec" and k == -1:
                ref = answer
            for metric, val in verify(answer, ref).items():
                errors[key][metric] = max(errors[key].get(metric, 0), val)
            if k >= 0:
                samples[key].append(elapsed)
    for (method, threads), times in samples.items():
        yield dict(
            name=name,
            n=model.n,
            ground=model.ground,
            ek=model.ek,
            directions=ref["gain"].size if pattern else 0,
            method=method,
            threads=threads,
            repeats=repeats,
            median_s=statistics.median(times),
            min_s=min(times),
            max_s=max(times),
            **{
                column: errors[method, threads].get(column, "")
                for column in (
                    "currents_rel",
                    "impedance_rel",
                    "input_power_rel",
                    "field_rel",
                    "gain_max_db",
                    "sky_abs",
                )
            },
        )


def summarize(rows):
    for pattern in (False, True):
        by_name = {}
        for r in rows:
            if bool(int(r["directions"])) == pattern:
                by_name.setdefault(r["name"], {})[r["method"], int(r["threads"])] = (
                    float(r["median_s"]) * 1000
                )
        print("Pattern", pattern, "models", len(by_name))
        for name in (
            "half",
            "manual1_loaded",
            "inverted_v",
            "horizontal_g0",
            "horizontal_g1",
            "yagi",
            "phased",
            "folded",
            "reflector_small",
            "reflector_free",
        ):
            if name in by_name:
                print(name, *[round(v, 3) for v in by_name[name].values()])
        for meth in ("tensor", "dispatch"):
            for threads in (1, 4):
                ratios = []
                for d in by_name.values():
                    kind = (
                        "operator"
                        if meth == "dispatch" and ("operator", threads) in d
                        else "tensor"
                    )
                    ratios.append(d["pynec", 1] / d[kind, threads])
                print(
                    meth,
                    threads,
                    "wins",
                    sum(r > 1 for r in ratios),
                    "median PyNEC / Torch",
                    f"{statistics.median(ratios):.4g}",
                )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("research/public_speed.csv"))
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--only", nargs="+")
    args = ap.parse_args()
    if not args.summary:
        if args.only and args.out == ap.get_default("out"):
            ap.error("Use --out for partial runs")
        with args.out.open("w", newline="") as file:
            writer = None
            for name, model in corpus():
                if model.ground == 2 or args.only and name not in args.only:
                    continue
                print(name, model.n, flush=True)
                for pattern in (False, True):
                    for row in measure(name, model, pattern):
                        if writer is None:
                            writer = csv.DictWriter(file, row.keys())
                            writer.writeheader()
                        writer.writerow(row)
                    file.flush()
    with args.out.open() as file:
        summarize(list(csv.DictReader(file)))
