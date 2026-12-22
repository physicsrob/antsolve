"""How much does the air gap between two insulated wires affect line impedance?"""

import torch

from antsolve import DefaultSolver
from antsolve.solvers.coated import RoundConductor
from antsolve.solvers.refinement import RefinementSample, Tolerance, check_refinement

LEFT = RoundConductor(radius=0.5e-3, outer_radius=1.0e-3, epsilon_r=2.3 - 0.04j)
RIGHT = RoundConductor(radius=0.8e-3, outer_radius=1.3e-3, epsilon_r=4.0 - 0.16j)
SOLVER = DefaultSolver()


def section(spacing_mm, order=64):
    return SOLVER.line_parameters(
        LEFT, RIGHT, spacing=spacing_mm * 1e-3, frequency_hz=10e6, order=order
    )


def compare_orders(spacing_mm):
    steps = []
    for order in (64, 96, 128):
        line = section(spacing_mm, order)
        steps.append(
            RefinementSample(
                order,
                setup=f"insulated pair at 10 MHz, {spacing_mm} mm centres, 2 V peak",
                values={
                    "impedance": line.characteristic_impedance,
                    "heat": line.jacket_heat(2.0).sum(),
                },
            )
        )
    return check_refinement(
        steps,
        tolerances={"impedance": Tolerance(absolute=0.001), "heat": Tolerance(relative=0.001)},
    )


def main():
    print("Centres (mm)    Z0 (ohm)              d(Re Z0)/mm    Jacket heat (uW/m at 2 V peak)")
    for distance in (2.4, 5.0):
        report = compare_orders(distance)
        if not report.met:
            raise ArithmeticError(f"Refine angular order for {report.unresolved}")
        d = torch.tensor(distance, dtype=torch.float64, requires_grad=True)
        line = section(d, 128)
        z = line.characteristic_impedance
        (slope,) = torch.autograd.grad(z.real, d)
        left, right = (1e6 * line.jacket_heat(2.0)).tolist()
        print(
            f"{distance:7.1f}         {z.real.item():7.3f} {z.imag.item():+.3f}j"
            f"      {slope.item():8.3f}        {left:6.2f}   {right:6.2f}"
        )


if __name__ == "__main__":
    main()
