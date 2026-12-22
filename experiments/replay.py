"""Verify a separate reproduction without making wall times into correctness tests."""

import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import median

import numpy as np

from .reference.models import ROOT

# Explicitly named exceptions only. 'ground' is a time in some files and a
# model parameter in others. 'ratio' also has both physical and timing uses.
PHASES = "prepare execute extract ground assembly factor backsolve pattern trio"
VARIABLE = {
    "reference": PHASES + " peak_process_kib",
    "scale": PHASES + " total peak_kib",
    "plain": "prepare execute extract peak_process_kib",
    "reuse": "seconds assembly ground_setup factor_and_solve far_field",
    "whole_sweep": "first_s total_s",
    "torch_timings": "total_s fill_s solve_s pattern_s min_s max_s",
    "torch_grad_cost": "forward_s backward_s total_s",
    "torch_circuit": "seconds",
    "memory": "initial_kib peak_kib forward_s backward_s",
    "native_legacy": "reference total ratio fill solve",
    "backends": "prepare fill fill_min solve current_projection total_components",
    "batch": "cold_study_s median_s solves_s",
    "gmres": "setup_s iteration_s full_lu_s",
    "precision": "seconds_fp64 seconds_mixed",
    "compile": "prepare_s first_call_s eager_s warm_s",
    "updates": "full_lu_s reuse_s pynec_full_s algebra_speedup",
    "parity": "seconds",
    "large": "seconds",
    "spectral": "seconds",
    "circuit": "seconds",
    "ground_array": "direct_s image_s solve_s",
}


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


# This is the *difference between two runs' residuals* in logarithmic units.
# The accuracy test on each individual residual still requires <1e-6 dB.
REPEAT_ATOL = {(name, "gain_error_db"): 1e-10 for name in ("reuse", "whole_sweep")}


def compare_tables(a, b):
    count, exact = 0, 0
    for i, (x, y) in enumerate(zip(table(a), table(b), strict=True), 2):
        if x.keys() != y.keys():
            raise AssertionError(f"Different columns for {a}")
        for k in x:
            if k in VARIABLE.get(a.stem, "").split():
                continue
            count += 1
            if x[k] == y[k]:
                exact += 1
            elif not math.isclose(
                float(x[k]), float(y[k]), rel_tol=1e-9, abs_tol=REPEAT_ATOL.get((a.stem, k), 1e-12)
            ):
                raise AssertionError(f"{a.name} row {i} field {k}: {x[k]} vs {y[k]}")
    if not count:
        raise AssertionError(f"Empty {a}")
    return count, exact


def evidence(root):
    path = root / "benchmarks/results"
    native = table(path / "native_legacy.csv")
    reuse = table(path / "reuse.csv")
    for n in [1024, 4096]:
        (row,) = [r for r in native if int(r["n"]) == n and r["threads"] == "4"]
        yield f"Native N = {n}", float(row["reference"]), float(row["total"])
    circuit = table(path / "circuit.csv")
    times = {r["method"]: float(r["seconds"]) for r in circuit if r["cases"] == "101"}
    yield (
        "101 terminations, reused PyNEC vs batch including setup",
        times["same_context"],
        times["include_setup"],
    )
    for pat in ["False", "True"]:

        def timing(m):
            return median(
                float(r["seconds"])
                for r in reuse
                if (r["env"], r["ground"], r["method"], r["pattern"]) == ("1025", "2", m, pat)
            )

        for name in ("reference", "lapack"):
            method = "PyNEC" if name == "reference" else "full LAPACK"
            what = "fields" if pat == "True" else "currents"
            yield f"Reuse vs {method} through {what}", timing(name), timing("reuse")

    if (path / "torch_timings.csv").is_file():
        series = table(path / "torch_timings.csv")

        def runtime(family, method, workers, threads):
            selected = [
                float(r["total_s"])
                for r in series
                if (r["family"], r["n"], r["method"], r["fill_threads"], r["solve_threads"])
                == (family, "1024", method, str(workers), str(threads))
            ]
            (time,) = selected
            return time

        for threads in (1, 4):
            yield (
                f"PyNEC / PyTorch operator, 1,024 irregular, {threads} PyTorch thread{'s' if threads > 1 else ''}",
                runtime("irregular", "pynec", 1, 1),
                runtime("irregular", "operator", threads, threads),
            )
        for family in ("regular", "irregular"):
            yield (
                f"PyTorch tensor / operator, 1,024 {family}, 4 workers",
                runtime(family, "tensor", 4, 4),
                runtime(family, "operator", 4, 4),
            )
        yield (
            "Direct / PyTorch operator, 1,024 irregular, 4 fill + 1 solve",
            runtime("irregular", "cpp", 4, 1),
            runtime("irregular", "operator", 4, 1),
        )
        t = {
            r["method"]: float(r["seconds"])
            for r in table(path / "torch_circuit.csv")
            if r["cases"] == "101"
        }
        yield (
            "101 terminations, reused PyNEC vs PyTorch operator including setup",
            t["same_context"],
            t["operator"],
        )
    if (path / "whole_sweep.csv").is_file():
        series = table(path / "whole_sweep.csv")
        for env, pat in [("77", "True"), ("1025", "False"), ("1025", "True")]:
            group = [r for r in series if (r["env"], r["pattern"]) == (env, pat)]
            medians = {
                key: median(float(r["total_s"]) for r in group if r["method"] == key)
                for key in ("reference", "lapack", "retained")
            }
            for key, label in [("reference", "PyNEC"), ("lapack", "full LAPACK")]:
                detail = "fields" if pat == "True" else "currents"
                yield (
                    f"Five spacings, {int(env):,} fixed segments, {detail} vs {label}",
                    medians[key],
                    medians["retained"],
                )


def verify(first, second):
    if first.resolve() == second.resolve():
        raise ValueError("Supply two different trees")
    base = first / "benchmarks"
    other = second / "benchmarks"
    decks = sorted(base.glob("**/*.nec"))
    if {f.relative_to(base) for f in decks} != {
        f.relative_to(other) for f in other.glob("**/*.nec")
    }:
        raise AssertionError("Different deck names")
    for f in decks + [base / "inventory.csv"]:
        if f.read_bytes() != (other / f.relative_to(base)).read_bytes():
            raise AssertionError(f"Different file {f}")
    packages = []
    for name in ("antsolve-decks.zip", "nbs-688.zip"):
        a, b = (d / name for d in (base, other))
        if a.read_bytes() != b.read_bytes():
            raise AssertionError(f"Archive mismatch for {name}")
        packages.append(
            f"- [{name}](../benchmarks/{name}) SHA-256 `{hashlib.sha256(a.read_bytes()).hexdigest()}`"
        )
    snapshots = list((base / "results").glob("*.npz"))
    extras = sorted((first / ".build/snapshots").glob("reflector_*.npz"))
    snapshots.extend(f for f in extras if f.name in ("reflector_free.npz", "reflector_soil.npz"))
    exact_arrays = arrays = 0
    for f in snapshots:
        with np.load(f) as x, np.load(second / f.relative_to(first)) as y:
            if x.files != y.files:
                raise AssertionError(f"Different arrays for {f}")
            for k in x.files:
                v, w = x[k], y[k]
                if v.shape != w.shape or v.dtype != w.dtype:
                    raise AssertionError(f"Different schema for {f} {k}")
                arrays += 1
                exact_arrays += int(np.array_equal(v, w))
                np.testing.assert_allclose(v, w, rtol=1e-10, atol=1e-12, equal_nan=False)
    tables = sorted(
        f
        for f in base.glob("**/*.csv")
        if f.name not in ("inventory.csv", "nec2c.csv", "nec2++.csv", "external.csv")
    )
    values = exact_values = 0
    for f in tables:
        n, e = compare_tables(f, other / f.relative_to(base))
        values += n
        exact_values += e
    gain_changes = [
        abs(float(x["gain_error_db"]) - float(y["gain_error_db"]))
        for name in ("reuse.csv", "whole_sweep.csv")
        if (base / "results" / name).is_file()
        for x, y in zip(
            table(base / "results" / name), table(other / "results" / name), strict=True
        )
        if x["gain_error_db"]
    ]
    lines = [
        "# Independent build replay on the same host",
        "",
        "The replay started with the source, descriptions and empty output directories. Both runs used the same dependency installations and machine. This tests reproducibility and sensitivity to timing noise. The two runs share the same reference engine.",
        "",
        f"- {len(decks)} identical deck files plus the identical SHA-256 inventory.",
        f"- {len(snapshots)} snapshots with {exact_arrays:,} of {arrays:,} arrays exactly equal.",
        f"- {len(tables)} CSV tables with {exact_values:,} of {values:,} non-timing fields identical as strings.",
        "",
        "All compared arrays and scalar values pass the numerical tolerances in [the checker](../experiments/replay.py). It excludes named timing and process memory columns from the equality test. It still checks operation counts, retained tensor storage, model parameters and solver diagnostics. Separate startup, core throughput and frequency timing studies in the research folder fall outside this replay.",
        "",
        f"The largest change between runs in the maximum pattern error across `reuse.csv` and `whole_sweep.csv` was {max(gain_changes):.3g} dB. This column allows 1e−10 dB absolute variation between runs. The separate accuracy limit per run is 1e−6 dB. See the [tolerance notes](reproduce.md).",
        "",
        "| End-to-end workload | First baseline / candidate (ms) | First speedup | Replay baseline / candidate (ms) | Replay speedup |",
        "| --- | --- | --- | --- | --- |",
    ]
    for (name, a, b), (label, c, d) in zip(evidence(first), evidence(second), strict=True):
        if label != name:
            raise AssertionError("Different workload order")
        lines.append(
            f"| {name} | {a * 1000:.1f} / {b * 1000:.1f} | {a / b:.2f}× | {c * 1000:.1f} / {d * 1000:.1f} | {c / d:.2f}× |"
        )
    lines.extend(
        [
            "",
            "Native runs use four workers during matrix fill, followed by a single-threaded dense solve. The circuit sweep uses the log-periodic antenna in example 5. The reflector reuse rows are the 1,025 + 41 segment example with Sommerfeld–Norton ground and five spacings. Timings vary with scheduling, CPU frequency and other work on the host. See [the methodology](performance.md).",
        ]
    )
    if (base / "results/torch_timings.csv").exists():
        lines.extend(
            [
                "",
                "The PyTorch rows are CPU-only. The direct path calls the same compiled fill and uses NumPy for the solve. The regular tensor row evaluates every pair. [The PyTorch study](pytorch.md) also times the regular-array shortcut and checks the cost of computing gradients.",
            ]
        )
    if (base / "results/whole_sweep.csv").exists():
        lines.extend(
            [
                "",
                "The five-spacing rows are measured wall times for the entire sequence with no factors prepared in advance. Each time is the median of three runs. The 77-segment environment is in free space with an 11-segment driver. The 1,025-segment environment is above soil with a 41-segment driver.",
            ]
        )
    lines.extend(
        ["", "Both solver-free archives were byte-identical across builds.", "", *packages]
    )
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("second_tree", type=Path)
    ap.add_argument("--save", action="store_true")
    args = ap.parse_args()
    result = verify(ROOT, args.second_tree)
    print(result, end="")
    if args.save:
        (ROOT / "research/replay.md").write_text(result)
