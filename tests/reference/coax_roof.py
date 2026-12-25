"""Reproduce the coupled-roof reference in docs/roof-coax.md with Bempp-cl.

Export only the drawing and impressed fields with Antsolve. The check
can run in a separate Python environment with no Antsolve or PyTorch.
"""

import argparse
from cmath import exp
from math import sqrt

import numpy as np


def export(path, offset_mm):
    from antsolve.solvers.joint import coax_roof

    roof = coax_roof(route=int(np.sign(offset_mm)), detour=abs(offset_mm) / 1000, choke=True)
    np.savez(path, points=roof.surface.points, triangles=roof.surface.triangles,
             drive=np.stack([p.drive for p in roof.ports]), length=roof.tem_length)


def project(space, xyz, drive):
    """Test the three impressed fields and integrate transverse shield flux."""
    b = np.zeros((space.global_dof_count, 3))
    current = np.zeros(space.global_dof_count)
    at_centroid = np.full((2, 1), 1 / 3)
    for face in np.flatnonzero(np.any(drive, axis=(0, 2))):
        a, c, d = xyz[face]
        area = np.linalg.norm(np.cross(c - a, d - a)) / 2
        values = space.evaluate(int(face), at_centroid)[:, :, 0]
        # A linear RWG function against a constant drive integrates exactly.
        np.add.at(b, space.local2global[face], area * values.T @ drive[:, face].T)

    # At the end of the 30 mm straight, take only the upstream triangles.
    z = xyz[:, :, 2]
    on_cut = np.isclose(z, -0.042, atol=1e-12, rtol=0)
    for face in np.flatnonzero((on_cut.sum(axis=1) == 2) & (z.max(axis=1) > -0.042 + 1e-12)):
        a, c = xyz[face, on_cut[face]]
        midpoint = on_cut[face, 1:, None] * 0.5
        values = space.evaluate(int(face), midpoint)[:, :, 0]
        np.add.at(current, space.local2global[face], -np.linalg.norm(a - c) * values[2])
    return b, current


def check(data, regular, singular):
    from bempp_cl import api as bem

    eta, k = 376.73, 6.283185308 * 435e6 / 299.8e6
    points, triangles = data["points"], data["triangles"]
    grid = bem.Grid(points.T.copy(), triangles.T.astype(np.uint32))
    rwg = bem.function_space(grid, "RWG", 0, include_boundary_dofs=False)
    snc = bem.function_space(grid, "SNC", 0, include_boundary_dofs=False)
    b, ring = project(rwg, points[triangles], data["drive"])
    params = bem.DefaultParameters()
    params.quadrature.regular = regular
    params.quadrature.singular = singular
    # Negative k selects the Green function for exp(+j omega t).
    operator = bem.operators.boundary.maxwell.electric_field(
        rwg, rwg, snc, -k, parameters=params, device_interface="numba",
        precision="double", assembler="dense",
    )
    z = eta * operator.weak_form().to_dense()
    print("Admittance (S)", b.T @ np.linalg.solve(z, b))
    rays = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]], float)
    far = bem.operators.far_field.maxwell.electric_field(
        rwg, rays.T.copy(), -k, parameters=params, device_interface="numba",
    )
    g = exp(-1j * k * sqrt(2.1) * float(data["length"]))
    for choke in (0, 500 + 200j):
        # The case is bonded. Put the choke directly in the field equation.
        j = np.linalg.solve(z + choke * np.outer(b[:, 2], b[:, 2]), b[:, 0])
        load = 1 / (b[:, 0] @ j)
        gamma = (load - 50) / (load + 50)
        j *= 0.5 * g * (1 + gamma)  # Wave launched by the matched source.
        field = eta * (far * bem.GridFunction(rwg, coefficients=j)).T
        print("Choke (ohm)", choke, "Input (ohm)", 50 * (1 + g*g*gamma) / (1 - g*g*gamma))
        print("Shield at 30 mm (mA)", 1000 * (ring @ j))
        print("Cartesian far fields (V)", field)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", help="path to a .npz file")
    parser.add_argument("--export-mm", type=float, help="write the signed detour and exit")
    parser.add_argument("--regular", type=int, default=8)
    parser.add_argument("--singular", type=int, default=10)
    args = parser.parse_args()
    if args.export_mm is not None:
        export(args.mesh, args.export_mm)
    else:
        with np.load(args.mesh) as drawing:
            check(drawing, args.regular, args.singular)
