"""Shared antenna controls. Lengths are in millimetres and angles in milliradians."""

import csv
from dataclasses import dataclass
from functools import lru_cache

import torch

from antsolve.design import Point, Voltage, mesh_for, wire
from antsolve.solvers.problem import Sampling, Wires
from tests.fixtures import FIXTURES


def offset_pair(solver, offset_mm, *, angle_mrad=None):
    """Two 14 m wires, 10 mm apart. Slide the parasitic along the common axis."""
    axis = offset_mm.new_tensor([0, 0, 7])
    shift = torch.stack([offset_mm.new_tensor(0.01), offset_mm.new_zeros(()), offset_mm * 0.001])
    other = axis
    if angle_mrad is not None:
        theta = angle_mrad * 0.001
        other = 7 * torch.stack((theta.sin(), theta.new_zeros(()), theta.cos()))
    wires = Wires(
        (-axis, axis, shift - other, shift + other),
        ((0, 1), (2, 3)),
        (offset_mm.new_tensor(0.001),) * 2,
    )
    sampling = Sampling.from_counts((7, 7), 1)
    drive = sampling.voltage_on_segment(4, 1.0)
    system = solver.prepare(wires, sampling, offset_mm.new_tensor(7.1e6))
    return 1 / system.excite((drive,)).port_currents_a[0]


def tilted_pair(solver, angle_mrad):
    """Rotate just the parasitic about its center, through exact parallelism."""
    return offset_pair(solver, angle_mrad.new_tensor(700.0), angle_mrad=angle_mrad)


@dataclass(frozen=True)
class Doublet:
    """Physical feeder legs with independently chosen segment counts."""

    cuts: tuple[int, int] = (7, 7)
    spacing_mm: float = 50
    routed: bool = False

    def start(self):
        return torch.tensor([10000.0, 14000.0, self.spacing_mm], dtype=torch.float64)

    def metal(self, dimensions):
        arm, rise, spacing = (dimensions / 1000).unbind()

        def pair(x, z):
            return Point(x, -spacing / 2, z), Point(x, spacing / 2, z)

        left, right = pair(0, 15)
        a, b = pair(3, 16 - rise) if self.routed else pair(0, 15 - rise)
        bends = pair(3, 11) if self.routed else ()
        wires = {
            "left": wire(left, Point(-arm, -spacing / 2, 15), radius=0.001),
            "right": wire(right, Point(arm, spacing / 2, 15), radius=0.001),
            "line_a": wire(a, *bends[:1], left, radius=0.001),
            "line_b": wire(b, *bends[1:], right, radius=0.001),
        }
        return wires, Voltage(minus=a, plus=b)

    @lru_cache(maxsize=None)
    def mesh(self):
        arm = (10,) if self.routed else (5,)
        bend = (5,) if self.routed else ()
        a, b = self.cuts
        counts = dict(left=arm, right=arm, line_a=(a,) + bend, line_b=(b,) + bend)
        return mesh_for(*self.metal(self.start()), counts=counts)

    def impedance(self, solver, dimensions):
        station = solver.solve(*self.metal(dimensions), mesh=self.mesh(), frequency_hz=7.1e6)
        return station.impedance_ohm.reshape(())


DOUBLETS = {
    "aligned": Doublet(),
    "staggered": Doublet((7, 8)),
    "tight": Doublet((7, 8), 10),
    "routed": Doublet((9, 9), 100, True),
    "routed-staggered": Doublet((9, 10), 100, True),
}


def port_cases():
    for offset in (700, 725, 736, 750, 775, 800, 1000):
        x = torch.tensor(float(offset), dtype=torch.float64)
        yield f"offset-{offset}", offset_pair, x
    for angle in (-0.5, -0.01, 0.0, 0.01, 0.5):
        x = torch.tensor(angle, dtype=torch.float64)
        yield f"tilt{angle:+g}", tilted_pair, x
    for name, model in DOUBLETS.items():
        yield name, model.impedance, model.start()


def port_results(solver):
    """Compare feed impedance and reactance gradients on the same fixed meshes."""
    with (FIXTURES / "integrals/ports.csv").open() as file:
        reference = list(csv.DictReader(file))
    for name, impedance, x in port_cases():
        rows = [r for r in reference if r["case"] == name]
        first = rows[0]
        target = complex(float(first["reference_r_ohm"]), float(first["reference_x_ohm"]))
        slopes = [float(row["reference_dx_ohm_per_unit"]) for row in rows]
        z = impedance(solver, x.requires_grad_())
        gradient = torch.autograd.grad(z.imag, x)[0].reshape(-1).numpy()
        yield name, z.item(), target, gradient, slopes
