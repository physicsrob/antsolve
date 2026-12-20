"""Fixed-mesh derivatives of one far-field intensity, with a reciprocal solve."""

import numpy as np

from .wave import far, plane

VIEW = np.array([0.6, 0, 0.8])
ANALYZER = np.array([0.8, 0, -0.6])


def recipe(cube):
    """Graded dielectric and a separate material variation for differencing."""
    x, y, z = (cube.points / cube.side).T
    chi = (1 + x) - 0.2j * (1 + 0.6 * y)
    direction = (1 + 0.7 * x + 0.5 * z) - 0.3j * (1 - 0.2 * y)
    return chi, direction


def intensity(cube, chi, **kwargs):
    """Co-polar scattering intensity in W/sr by direct field projection."""
    m, _ = cube.solve(plane(cube), chi, **kwargs)
    f = far(cube, m, VIEW)[0] @ ANALYZER
    return abs(f) ** 2 / (2 * cube.eta)


def reciprocal(cube, chi, **kwargs):
    """Intensity and separate derivatives w.r.t. relative permittivity and loss.

    The loss parameter is minus the imaginary part of relative permittivity.
    Two solves, irrespective of the number of material parameters.
    """
    inc = np.stack([plane(cube), plane(cube, -VIEW, ANALYZER)], axis=-1)
    m, e = cube.solve(inc, chi, **kwargs)
    r = (inc[..., 1] * m[..., 0]).sum()
    dr = (1j * cube.k * cube.dv / cube.eta) * (e[..., 0] * e[..., 1]).sum(axis=1)
    scale = cube.k**2 * cube.eta / (32 * np.pi**2)
    factor = 2 * scale * r.conj() * dr
    return scale * abs(r) ** 2, factor.real, factor.imag


def automatic(cube, chi):
    """Differentiate a direct complex dense solve with PyTorch at small n."""
    import torch

    inc = torch.tensor(plane(cube).ravel())
    rec = torch.tensor(plane(cube, -VIEW, ANALYZER).ravel())
    eps = torch.tensor(chi.real, requires_grad=True)
    loss = torch.tensor(-chi.imag, requires_grad=True)
    contrast = (eps - 1j * loss).repeat_interleave(3)
    g = torch.tensor(cube.green())
    e = torch.linalg.solve(torch.eye(len(inc), dtype=g.dtype) - g * contrast, inc)
    m = (1j * cube.k * cube.dv / cube.eta) * contrast * e
    u = (cube.k**2 * cube.eta / (32 * np.pi**2)) * torch.dot(rec, m).abs().square()
    de, dl = torch.autograd.grad(u, (eps, loss))
    return u.item(), de.numpy(), dl.numpy()


def directional(cube, step=1e-4):
    """Check the gradient on all cells at once using centered differences."""
    chi, change = recipe(cube)
    u, de, dl = reciprocal(cube, chi)
    slope = de @ change.real - dl @ change.imag
    fd = (intensity(cube, chi + step * change) - intensity(cube, chi - step * change)) / (2 * step)
    return u, slope, fd
