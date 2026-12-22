"""Reproduce the flat three-feed power audit in protocol.md."""

import json
from pathlib import Path

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, cube, surface

from .assess import assess, mixture, pack, unpack
from .forms import angular, inward, radiation, triangle_field

CENTER = np.array([0.105, 0.010, 0.050])
MIX = np.array([1, 0.7j, -0.4 + 0.2j])
DATA = Path(__file__).with_name("strips.json")


def strip(center):
    y, z = np.meshgrid(np.linspace(-0.01, 0.01, 3), np.linspace(-0.16, 0.16, 9), indexing="ij")
    points = center + np.column_stack((np.zeros(y.size), y.ravel(), z.ravel()))
    triangles = []
    for i, j in np.ndindex(2, 8):
        a = i * 9 + j
        quad = [a, a + 9, a + 10, a + 1]
        if (i + j) % 2:
            quad = quad[1:] + quad[:1]
        triangles.extend([quad[:3], (quad[0], quad[2], quad[3])])
    return surface(points, triangles)


def region(body, center):
    drive = np.zeros_like(body.triangles, dtype=float)
    drive[np.abs(body.xyz[:, :, 2].mean(axis=1) - center) < 0.02, 2] = 25.0
    return Port(body, drive)


def outgoing(solutions, angles, triangle_order):
    n, w = angular(angles)
    return radiation(triangle_field(solutions, n, triangle_order), w)


@torch.no_grad()
def run(system, *, epsilon_r=None):
    def solve(v):
        return system.solve(epsilon_r=epsilon_r, voltage=v)

    y = system.admittance_matrix(epsilon_r=epsilon_r).numpy()
    units = [solve(v) for v in np.eye(3)]
    direct = np.column_stack([s.current.numpy() for s in units])

    def heat(order):
        return [] if epsilon_r is None else [inward(units, CENTER, 0.033, order)]

    report = assess(y, outgoing(units, 12, 6), heat(24), outgoing(units, 8, 4), heat(18))
    report["Y_direct"] = pack(direct)
    report["unit_error"] = float(np.linalg.norm(direct - y) / np.linalg.norm(y))
    for key, v in (("weak", unpack(report["weak_voltage"])), ("mixed", MIX / np.linalg.norm(MIX))):
        solution = solve(v)
        heat_w = solution.absorbed_powers(order=12).numpy()
        report[key] = mixture(report, solution, heat_w)
    report["pass"] &= (
        report["unit_error"] < 1e-9 and report["weak"]["pass"] and report["mixed"]["pass"]
    )
    return report


def main():
    a, b = strip([0, 0, 0]), strip([0.040, 0.005, 0.010])
    ports = (region(a, -0.020), region(b, -0.010), region(a, 0.060))
    system = DefaultSolver().prepare_surfaces(ports, frequency_hz=300e6, solid=cube(CENTER, 0.044, 2))
    results = {"bare": run(system.without_solid()), "cube": run(system, epsilon_r=2 - 0.2j)}
    DATA.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    for name, report in results.items():
        for key in (
            "pass",
            "weak_accepted_W",
            "balance",
            "radiation_change",
            "flux_change",
            "heat_change_bound",
            "incoherent",
            "weak",
            "mixed",
        ):
            print(name, key, report.get(key))
    if not all(report["pass"] for report in results.values()):
        raise SystemExit("One or more power checks failed. See strips.json.")


if __name__ == "__main__":
    main()
