"""Measure physical-source work and sensitivities in the installed axial solver."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np
import torch

from antsolve.solvers.axial._meridian import solve
from antsolve.solvers.axial._types import Section
from antsolve.solvers.joint.types import K_PER_HZ


RODS = Section(0.5, 0.001, 0.002, 0.0005, 0.00105, 0.0015, 0.0, 0.002)
OPEN = Section(0.5, 0.001, 0.5 / 21)
WAVE = K_PER_HZ * 285e6
CAP = 2 << 30
LOSSY = 2 - 0.1j
DIRECTORY = Path(__file__).resolve().parent


def _pair(row, key, x):
    value = complex(x)
    row[key + "_re"] = value.real
    row[key + "_im"] = value.imag


def measure(section, k, level, epsilon, case):
    field = solve(section, k, torch.tensor(epsilon, dtype=torch.complex128), level, CAP)
    row = {
        "case": case,
        "level": level,
        "radius_mm": 1e3 * (section.source_radius or 0.0),
        "nr": len(field.r),
        "nz": len(field.z),
        "residual": field.residual,
        "heat_W": field.heat.item(),
    }
    _pair(row, "Y_S", field.current.item())
    # Independently integrate the one-volt work at the original trace
    # using a Gauss rule, without the source weights used by normalize.
    q = field.q.numpy()
    g, b = section.span, section.source_radius
    p = field.degree
    nodes, w = np.polynomial.legendre.leggauss(p + 1)
    indices = np.arange(p + 1)
    x = (nodes + 1) * p / 2
    shape = []
    for i in indices:
        other = indices[indices != i]
        shape.append(np.prod((x[:, None] - other) / (i - other), axis=1))
    stop = int(np.searchsorted(field.z, g / 2))
    ids = np.arange(0, stop, p)[:, None] + indices

    def average(trace):
        integral = (trace[..., ids] @ np.array(shape)) @ w
        return integral @ np.diff(field.z[: stop + 1 : p]) / g

    if b is None:
        i = np.searchsorted(field.r, section.radius)
        error = abs(average(q[i + 1] - q[i]) / field.current.item() - 1)
        row.update(profile="", rim_re="", rim_im="")
    else:
        i = np.searchsorted(field.r, b)
        # Ampere: Q(b,z) - I = j k pi b^2 E_avg / eta.
        e = (q[i] - field.current.item()) * (376.73 / (1j * np.pi * k * b * b))
        error = abs(g * average(e) + 1)
        # The gap average inside the current cylinder is proportional
        # to r J1(kr). Check it at every positive radial station.
        profile = average(q[1 : i + 1])
        x = k * field.r[1 : i + 1]
        if max(x) > 0.01:
            raise ValueError("increase the small-argument Bessel approximation")
        expected = x**2 * (1 - x**2 / 8 + x**4 / 192 - x**6 / 9216)
        row["profile"] = max(abs(profile / (profile[-1] * expected / expected[-1]) - 1))
        a = section.radius
        rim = q[np.searchsorted(field.r, a)]
        voltage = -g * average(rim - field.current.item()) * 376.73 / (1j * np.pi * k * a**2)
        _pair(row, "rim", voltage / field.current.item())
    row["work_error"] = error
    return row


def responses(level):
    # Retain the same grid at relative permittivity one, then remove
    # the annulus independently to measure the effect of its mesh.
    for b in (0.25, 0.50, 0.75, 1.0):
        for name, eps in (("air", 1.0), ("collar", LOSSY)):
            yield measure(replace(RODS, source_radius=b * 0.001), WAVE, level, eps, name)
    bare = replace(RODS, inner=0.0, outer=0.0, end=0.0)
    yield measure(bare, WAVE, level, 1.0, "bare")
    yield measure(OPEN, K_PER_HZ * 299792458, level, 1.0, "span")


def differential(level, epsilon):
    """Real material and positive loss, differentiated in a mixed direction."""
    t = torch.tensor([epsilon.real, -epsilon.imag], dtype=torch.float64)
    v = t.new_tensor([0.6, 0.8])

    def function(coefficients):
        eps = torch.complex(coefficients[0], -coefficients[1])
        f = solve(RODS, WAVE, eps, level, CAP)
        probe = f.q[np.searchsorted(f.r, RODS.outer), np.searchsorted(f.z, RODS.end)]
        return torch.stack((f.current.real, f.current.imag, probe.real, probe.imag, f.heat))

    value, jvp = torch.func.jvp(function, (t,), (v,))
    # Use a reverse pass on a real scalar involving both fields and heat.
    weights = t.new_tensor([1.0, 2.0, -1.0, 0.25, 10.0])
    x = t.clone().requires_grad_()
    reverse = torch.autograd.grad(weights @ function(x), x)[0]
    row = {
        "level": level,
        "loaded": int(epsilon != 1),
        "heat_W": value[-1].item(),
        "heat_jvp": jvp[-1].item(),
        "reverse": (reverse @ v).item(),
        "forward": (weights @ jvp).item(),
    }
    for label, arr in (("value", value), ("jvp", jvp)):
        _pair(row, "Y_" + label, complex(*arr[:2].tolist()))
        _pair(row, "probe_" + label, complex(*arr[2:4].tolist()))
    # A second-order forward difference avoids crossing into gain at air.
    h = 0.005
    plus = function(t + h * v)
    if epsilon == 1:
        fd = (-3 * value + 4 * plus - function(t + 2 * h * v)) / (2 * h)
    else:
        fd = (plus - function(t - h * v)) / (2 * h)
    _pair(row, "Y_fd", complex(*fd[:2].tolist()))
    _pair(row, "probe_fd", complex(*fd[2:4].tolist()))
    row["heat_fd"] = fd[-1].item()
    return row


def save(name, rows):
    path = DIRECTORY / (name + ".csv")
    writer = None
    with path.open("w", newline="") as f:
        for row in rows:
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
            print(name, row.get("case", row.get("loaded")), row.get("radius_mm", ""), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("levels", nargs="+", type=int, choices=(1, 2, 3))
    parser.add_argument("--derivatives", action="store_true")
    args = parser.parse_args()
    for level in args.levels:
        if args.derivatives:
            save(f"material-{level}", (differential(level, e) for e in (1 + 0j, LOSSY)))
        else:
            save(f"work-{level}", responses(level))
