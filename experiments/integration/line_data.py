"""Load the independent reference suites in the same derivative coordinates."""

import csv
import json
from pathlib import Path

import numpy as np

from .derivatives import NAMES, data, reference

EVIDENCE = Path(__file__).parent / "evidence"
SUPPLIED = Path(__file__).resolve().parents[2] / "research" / "wire_integrals"
AXES = ("M",) + NAMES
LIMIT = 1e-10


def supplied():
    """Use the direct-Hessian results, preserving their full decimal precision."""
    inputs = json.loads((EVIDENCE / "line-inputs.json").read_text())
    ref = np.full((len(inputs), len(AXES), 3, 3), np.nan, dtype=np.clongdouble)
    indices = {name: i for i, name in enumerate(inputs)}
    # The two Jacobians put the same rotations in different places.
    directions = {f"{a}{i}": f"{b}{i}" for a, b in (("u", "r"), ("v", "s")) for i in "xyz"}
    with (SUPPLIED / "entries.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            name = row["quantity"]
            axis = directions.get(name, name)
            idx = (indices[row["case"]], AXES.index(axis), int(row["m"]), int(row["n"]))
            if not np.isnan(ref[idx]):
                raise ValueError(f"duplicate reference row {idx}")
            ref[idx] = np.longdouble(row["reference_real"]) + 1j * np.longdouble(
                row["reference_imag"]
            )
    if not np.isfinite(ref).all():
        raise ValueError("missing or non-finite reference entry")
    return inputs, ref


def independent(inputs):
    """Check both orders per complex component, including small derivatives."""
    if np.finfo(np.longdouble).nmant < 63:
        raise RuntimeError("The independent integral requires extended precision NumPy.")
    values, drift = [], []
    for label, p in inputs.items():

        def result(order):
            m, der = reference(**p, order=order)
            return np.concatenate((m[None], der))

        coarse, fine = result(14), result(20)
        change = (abs(coarse - fine) / (1 + abs(fine))).max()
        if not change <= LIMIT / 10:
            raise ArithmeticError(f"{label} needs finer reference integration")
        values.append(fine)
        drift.append(float(change))
    return np.array(values), max(drift)


def extended():
    inputs = dict(data())
    return inputs, independent(inputs)[0]


def rotated():
    """Recompute the rounded geometry in the world frame at two radii."""
    frame = np.array([[0.8, 0, 0.6], [0.36, 0.8, -0.48], [-0.48, 0.6, 0.64]])
    u, S, T = np.array([0, 0, 1.0]), 0.25, 0.19
    inputs = {}
    for a in (2e-4, 5e-5):
        for label, v in (
            ("right", [1.0, 0, 0]),
            ("bent", [0.6, 0, 0.8]),
            ("straight", [0.0, 0, 1]),
            ("reversed", [0.0, 0, -1]),
        ):
            v = np.asarray(v)
            d = -S * u - (T if v[2] >= 0 else -T) * v
            inputs[f"{label}-{a:g}"] = dict(
                delta=frame @ d, u=frame @ u, v=frame @ v, S=S, T=T, a=a
            )
    return inputs, independent(inputs)[0]


def suites():
    for name, load in (("supplied", supplied), ("original", extended), ("rotated", rotated)):
        yield name, load()
