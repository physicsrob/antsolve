"""Small monolithic PyTorch reference including the complete feedback loop.

For this check we keep the metal geometry fixed and translate the block by
integrating Lagrange interpolation polynomials at moving Gauss points.
Autograd differentiates the interpolation, drive normalization and dense solve.
"""

import numpy as np
import torch

from ..reflector import model
from ..volume.vie import Cube
from .air import Resolution
from .coupling import Metal, Volume, solve
from .evidence import complex_columns, save
from .interpolate import Region, SIDE


def _averages(cube, region, displacement):
    """Integrate degree p-1 exactly. Keep sampling positions in the graph."""
    p, n = region.order, cube.n
    x, w = np.polynomial.legendre.leggauss((p + 1) // 2)
    centers = cube.points[:n, 2]
    cell = torch.as_tensor(centers[:, None] + 0.5 * cube.h * x)
    t = (cell + displacement[:, None, None]) * (2 / region.width)
    if t.detach().abs().max() > 1:
        raise ValueError("center moved outside sampling box")
    # Direct Lagrange products, without poles at the sample nodes.
    nodes = torch.as_tensor(region.nodes)
    eye = torch.eye(p, dtype=torch.bool)
    diff = t[..., None, None] - nodes
    denominator = torch.where(eye, 1.0, nodes[:, None] - nodes)
    basis = torch.where(eye, 1.0, diff / denominator).prod(-1)
    return torch.einsum("hnli,l->hni", basis, torch.as_tensor(w / 2))


def _cartesian_apply(maps, columns):
    n = maps.shape[-1]
    b = columns.reshape(n, n, n, 3, -1)
    for i, q in enumerate(maps.unbind()):
        b = torch.tensordot(q.to(columns.dtype), b, dims=([1], [i])).movedim(0, i)
    return b.reshape(-1, columns.shape[1])


def impedance(metal, cube, region, samples, contrast, shift):
    """Dense metal current + internal-field equations, valid also in air."""
    a, v = (torch.as_tensor(q, dtype=torch.complex128) for q in (metal.Z, metal.v))
    g = torch.as_tensor(cube.green())
    b = _cartesian_apply(_averages(cube, region, shift), torch.as_tensor(samples))
    if contrast.ndim:
        contrast = contrast.repeat_interleave(3)
    alpha = 1j * cube.k * cube.dv / cube.eta
    top = torch.cat((a, -alpha * contrast * b.T), dim=1)
    base = torch.cat((-b, torch.eye(len(g), dtype=g.dtype) - contrast * g), dim=1)
    source = torch.cat((v, v.new_zeros(len(g))))
    x = torch.linalg.solve(torch.cat((top, base)), source)
    return 1 / (v @ x[: len(v)])


def _grad(z, q, *, again=False):
    real, imag = (
        torch.autograd.grad(t, q, create_graph=again, retain_graph=True)[0]
        for t in (z.real, z.imag)
    )
    return torch.complex(real, imag)


def comparison(metal, cube, region, field, chi):
    b = Volume(cube, region, field, chi)
    result = solve(metal, b, tol=1e-13)
    shift = torch.zeros(3, dtype=torch.float64, requires_grad=True)
    eps = torch.tensor(float(np.real(chi)), dtype=torch.float64, requires_grad=True)
    z = impedance(metal, cube, region, field, eps + 1j * float(np.imag(chi)), shift)
    s = _grad(z, eps, again=True)
    position = _grad(z, shift)
    g = b.gradients(result)
    checks = [("Z", z.item(), result.z), ("dchi", s.item(), g[0])]
    checks.extend(
        ("d" + axis, pos, ref)
        for axis, pos, ref in zip("xyz", position.tolist(), g[1:], strict=True)
    )
    if not chi:
        mixed = _grad(s, shift).tolist()
        checks.extend(
            ("T" + axis, tx, ref)
            for axis, tx, ref in zip("xyz", mixed, b.linearized(metal)[1:], strict=True)
        )
    for key, val, reference in checks:
        yield dict(
            epsilon_re=1 + np.real(chi),
            epsilon_im=np.imag(chi),
            quantity=key,
            **complex_columns(automatic=val, reciprocal=reference),
            error=abs(val - reference),
            scale=max(1.0, abs(reference)),
        )


def study():
    m = Resolution(wire=1, plate=8).assemble()
    metal, cube, region = Metal(m), Cube(4, SIDE, m.k), Region(8)
    field = model.electric(m, region.points, order=7)
    for chi in (0.0, 1.0, 1 - 0.2j, 3 - 0.2j):
        yield from comparison(metal, cube, region, field, chi)


if __name__ == "__main__":
    rows = list(study())
    err = max(r["error"] / r["scale"] for r in rows)
    print(len(rows), "values, largest scaled discrepancy", err)
    if not np.isfinite(err) or err > 2e-9:
        raise AssertionError("autograd did not reproduce the coupled sensitivities")
    save("automatic.csv", rows)
