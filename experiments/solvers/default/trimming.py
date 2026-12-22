"""Compare impedance sensitivities at the shack on two independently checked meshes."""

import argparse

import torch

from examples.routed_doublet import layout
from experiments.solvers.validation.controls import write
from antsolve import DefaultSolver, NEC2
from antsolve.design import PerfectGround, mesh_for
from antsolve.design.diagnostics import power_balance


def study(solver, mesh):
    # Keep the cuts fixed in each comparison.
    # Changing spacing moves the terminals and the voltage spans the new gap.
    def impedance(x):
        wires, feed, soil = layout(*(x / 1000))
        station = solver.solve(wires, feed, mesh=mesh, ground=soil, frequency_hz=7.1e6)
        return station.impedance_ohm

    x = torch.tensor([10000.0, 100.0], dtype=torch.float64, requires_grad=True)
    z = impedance(x)
    (dr,) = torch.autograd.grad(z.real, x, retain_graph=True)
    (dx,) = torch.autograd.grad(z.imag, x)
    for i, (name, change) in enumerate((("arm", -10.0), ("spacing", 1.0))):
        dz = complex(dr[i].item(), dx[i].item())

        def trial(step):
            values = x.detach().clone()
            values[i] += step
            return impedance(values).item()

        row = dict(
            solver=solver.name,
            cuts=mesh.segment_count,
            parameter=name,
            r=z.real.item(),
            x=z.imag.item(),
            dr_per_mm=dz.real,
            dx_per_mm=dz.imag,
        )
        for label, h in (("central", abs(change) / 10), ("smaller", abs(change) / 40)):
            fd = (trial(h) - trial(-h)) / (2 * h)
            row[label + "_step_mm"] = h
            row[label + "_relative_error"] = abs(fd - dz) / abs(dz)
        delta = trial(change) - z.item()
        yield dict(
            **row,
            step_mm=change,
            dr=delta.real,
            dx=delta.imag,
            step_error_ohm=abs(delta - dz * change),
        )


@torch.no_grad()
def widening(solver, mesh):
    """Does adding 1 mm still raise or lower resistance in other environments?"""
    for name in "free", "perfect", "sommerfeld":
        for mm in 100, 101:
            wires, feed, soil = layout(spacing_m=mm / 1000)
            opts = dict(
                free={},
                perfect=dict(ground=PerfectGround()),
                sommerfeld=dict(ground=soil, ground_model="sommerfeld"),
            )[name]
            station = solver.solve(wires, feed, mesh=mesh, frequency_hz=7.1e6, **opts)
            z = station.impedance_ohm.item()
            row = dict(
                solver=solver.name,
                cuts=mesh.segment_count,
                ground=name,
                spacing_mm=mm,
                r=z.real,
                x=z.imag,
                radiation_r="",
                quadrature_change_ohm="",
            )
            if name != "sommerfeld":
                p = power_balance(station, orders=(16, 32))
                scale = 2 / station.feed_current_a.abs().square().item()
                row.update(
                    radiation_r=p.far_w.item() * scale,
                    quadrature_change_ohm=p.quadrature_change_w.item() * scale,
                )
            yield row


def rows(measure=study):
    wires, feed, _ = layout()
    coarse = mesh_for(wires, feed, max_length_m=1.0)
    fine = coarse.subdivide(wire_factor=2, drive_factor=2)
    for method in (NEC2(), DefaultSolver()):
        for mesh in coarse, fine:
            yield from measure(method, mesh)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ground", action="store_true", help=widening.__doc__)
    write(rows(widening if parser.parse_args().ground else study))
