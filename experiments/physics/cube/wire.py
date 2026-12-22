"""Use the actual default solver, keeping feed location and active span fixed."""

import numpy as np
import torch
from antsolve import DefaultSolver
from antsolve.design import Point, Voltage, mesh_for, wire

from .reference import Dipole, slopes


class BareWire:
    def __init__(self, arm_cuts=40, drive_cuts=4, dipole=Dipole()):
        self.dipole = dipole
        h, g = dipole.half_length_m, dipole.drive_width_m / 2
        a, b, c, d = [Point(0, 0, z) for z in (-h, -g, g, h)]
        wires = {
            "lower": wire(a, b, radius=dipole.radius_m),
            "upper": wire(c, d, radius=dipole.radius_m),
        }
        source = Voltage(b, c)
        mesh = mesh_for(
            wires, source, counts={name: (arm_cuts,) for name in wires}, drive_parts=drive_cuts
        )
        with torch.inference_mode():
            self.state = DefaultSolver().solve(wires, source, mesh=mesh, frequency_hz=dipole.frequency_hz)
        self.impedance = self.state.impedance_ohm.item()

    def field(self, points_m):
        """Unclipped exterior field, including both current and line charge."""
        e, _ = self.state._near_fields(np.asarray(points_m), exterior=True)
        return e / self.state.feed_current_a.item()

    def grid(self, radius_m, z_m, *, ring_samples=0):
        """Optionally average the same line solution over shifted source axes.

        This uses azimuthal symmetry of a bare straight wire in free space.
        Sum field vectors before forming the unconjugated product.
        """
        r, z = np.meshgrid(radius_m, z_m, indexing="ij")
        if ring_samples:
            if ring_samples < 2 or ring_samples % 2:
                raise ValueError("use an even number of azimuths")
            a = self.dipole.radius_m
            total = np.zeros((len(r), len(z_m), 2), complex)
            # Midpoint pairs at +/- phi cancel the transverse y component.
            for i in range(ring_samples // 2):
                angle = (2 * i + 1) * np.pi / ring_samples
                x = r - a * np.cos(angle)
                y = np.full(r.size, -a * np.sin(angle))
                nodes = np.column_stack((x.ravel(), y, z.ravel()))
                total += self.field(nodes)[:, [0, 2]].reshape(total.shape)
            total *= 2 / ring_samples
            return total[:, :, 0], total[:, :, 1]
        nodes = np.column_stack((r.ravel(), np.zeros(r.size), z.ravel()))
        e = self.field(nodes)
        return e[:, 0].reshape(r.shape), e[:, 2].reshape(r.shape)

    slopes = slopes
