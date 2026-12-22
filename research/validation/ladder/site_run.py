"""Measure metal currents in the public tube model at fixed world heights."""

import argparse
from pathlib import Path

import numpy as np
import torch

from examples.feeder_clearance import doublet
from examples.feeder_wall import panel
from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import Jacket, Port, surface
from antsolve.solvers.joint.feeder import pair_currents

from .cuts import B, COPPER, FREQUENCY, GUIDES, JACKET, WALL, Z, Balance, save
from .edge import surface_port
from .reciprocity import TESTS, monitor, record


def model(case):
    control, arm = case.split("_")
    level = 2 if control == "fine" else 1
    exchange = 0 if arm == "equal" else -1 if control == "mirror" else 1
    port = doublet(level, exchange=exchange)
    if control == "edge":
        port = surface_port(port)
    solid = panel((10, 1, 20) if level == 2 else (8, 1, 16), centered=True)
    if control == "short":
        chosen = np.flatnonzero(port.drive)
        drive = np.zeros_like(port.drive)
        drive[chosen[1:-1]] = 1 / 0.020
        if not np.isclose(drive @ port.surface.length, 1):
            raise ValueError("central drive has changed")
        port = Port(port.surface, drive)
    if control == "mirror":
        solid = surface(solid.points * [-1, -1, 1], solid.triangles, closed=True)
    return DefaultSolver().prepare_surfaces(
        (port, monitor(port.surface)) if case in TESTS else port,
        frequency_hz=FREQUENCY,
        conductivity=COPPER,
        solid=solid,
        ground=Soil(epsilon_r=13, conductivity_s_per_m=0.005),
        order=10 if level == 2 else 8,
        mutual_order=7 if level == 2 else 6,
        limit_bytes=6 * 2**30,
    )


def read(tx, legs=((0, 18), (0, 8))):
    pair = pair_currents(tx, *legs, Z, direction=(0, 0, 1))
    rad = tx.power_split(order=10)
    p = Balance(
        1 / tx.current[0].item() if tx.current.ndim else tx.impedance.item(),
        tx.accepted_power.item(),
        rad.radiated.item(),
        rad.ground.item(),
        tx.conductor_losses.sum().item(),
        tx.jacket_losses.sum().item(),
        tx.absorbed_power(order=10).item(),
        float(tx.relative_residual),
    )
    return p, pair.first.numpy(), pair.second.numpy()


@torch.no_grad()
def solve(out, case):
    torch.set_num_threads(1)
    jacket = Jacket(B, JACKET)
    states = ("no_wall", "wall", "air") if case == "guide_equal" else ("no_wall", "wall")
    out.mkdir(parents=True, exist_ok=True)
    system = model(case)
    for state in states:
        path = out / f"{case}_{state}.csv"
        if path.exists():
            continue
        scope = system.without_solid() if state == "no_wall" else system
        epsilon = {"no_wall": None, "wall": WALL, "air": 1}[state]
        if case in TESTS:
            tx, rx = scope.solve_drives(np.eye(2), jacket=jacket, epsilon_r=epsilon)
            record(out, case, state, tx, rx)
            del rx
        else:
            tx = scope.solve(jacket=jacket, epsilon_r=epsilon)
        save(path, case, state, *read(tx))
        del tx


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("case", choices=GUIDES)
    solve(**vars(parser.parse_args()))
