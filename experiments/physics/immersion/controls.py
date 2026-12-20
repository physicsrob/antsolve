"""Checks with specified independent controls for the uniform-medium study."""

from math import pi

import numpy as np
import torch

from .cylinder import C0, EPS0, ETA0, Medium, Tube, gauss, piecewise, real, solve

FREQ = 150e6
INNER, OUTER = 0.35, 0.80


def scaling(hz, er):
    """Solve twice, with physical excitation, geometry and cuts held fixed."""
    n = np.sqrt(er)
    vac = solve(Medium(hz * n, 1), 84)
    wet = solve(Medium(hz, er), 84)
    u = np.linspace(-0.9, 0.95, 15)
    r = np.linspace(0.31, 1.3, len(u))
    e0, t0, h0 = vac.fields(r, u)
    e, t, h = wet.fields(r, u)
    f, f0 = wet.far(u), vac.far(u)
    gain0 = 2 * pi * abs(f0) ** 2 / (ETA0 * vac.accepted.item())
    gain = 2 * pi * abs(f) ** 2 / (ETA0 / n * wet.accepted.item())
    pairs = [
        (1 / wet.admittance, 1 / (n * vac.admittance)),
        (wet.current, n * vac.current),
        (wet.accepted, n * vac.accepted),
        (e, e0),
        (t, t0),
        (h, n * h0),
        (f, f0),
        (gain, gain0),
    ]
    return max(np.max(abs(np.asarray(a - b))) / np.max(abs(np.asarray(b))) for a, b in pairs)


def hertzian(host, r, u):
    """Mirmoosa et al. (2019), Eqs. 6 and 7 for a unit A m current moment."""
    k = host.k.item()
    s = np.sqrt(1 - u**2)
    b = 1 + 1j * k * r
    g = np.exp(-1j * k * r) / (4 * pi * r)
    e = g / (1j * host.omega * host.epsilon.item() * r**2)
    fields = np.stack([2 * u * b * e, s * (b - (k * r) ** 2) * e, s * b * g / r])
    k0 = host.omega / C0
    n = k / k0
    a, x = -n.imag, k0 * r
    flux = (
        ETA0
        * k0**2
        * n.real
        / (12 * pi)
        * np.exp(-2 * x * a)
        * (
            1
            + 2 * a / (abs(n) ** 2 * x)
            + 4 * a**2 / (abs(n) ** 4 * x**2)
            + 2 * a / (abs(n) ** 4 * x**3)
        )
    )
    return fields, flux


def shrink(sigma, h):
    """A triangular current of peak 1/h has fixed unit moment as h shrinks."""
    host = Medium(FREQ, 4, sigma)
    r, u = np.array([0.025, 0.11, 0.65, 1.5]), np.array([0.86, -0.3, 0.57, 0.75])
    fields, power = hertzian(host, r, u)
    nodes = torch.tensor([0, 1 / h, 0], dtype=torch.complex128)
    sheet = piecewise(host, Tube(2 * h, h / 20, h), nodes, axial=6)
    projected = np.stack(sheet.fields(r, u))
    flux = np.array([sheet.flux(radius, 16).item() for radius in r])
    return np.max(abs(projected / fields - 1)), np.max(abs(flux / power - 1))


def differentiate(sigma, n):
    """Gradients of input impedance and fraction of accepted power crossing r."""
    er, loss, r = (real(x).requires_grad_() for x in (4, sigma, OUTER))
    s = solve(Medium(FREQ, er, loss), n)
    z = 1 / s.admittance
    p = s.flux(r, 16) / s.accepted
    grads = [torch.autograd.grad(v, (er, loss), retain_graph=True) for v in (z.real, z.imag)]
    dz = np.array([complex(a.item(), b.item()) for a, b in zip(*grads, strict=True)])
    dp = np.array([a.item() for a in torch.autograd.grad(p, (er, loss, r))])
    with torch.no_grad():
        t, w = gauss(16)
        e, et, _ = s.fields(OUTER, 2 * t - 1)
        density = w @ (e.abs() ** 2 + et.abs() ** 2)
        local = -2 * pi * OUTER**2 * sigma * density / s.accepted
    np.testing.assert_allclose(dp[2], local.item(), atol=1e-10)
    np.testing.assert_allclose(dz[1], -1j * dz[0] / (s.host.omega * EPS0), rtol=1e-10)
    return z.item(), dz, p.item(), dp


def zero_loss_step(step, n, z, dz):
    def vacuum(offset):
        return 1 / solve(Medium(2 * FREQ * (1 + offset), 1), n).admittance.item()

    # nf times dZ_vac/d(nf), with refractive index n_ref = 2.
    sweep = (vacuum(step) - vacuum(-step)) / (2 * step)
    er_slope = (sweep - vacuum(0)) / 16
    ds = 4 * Medium(FREQ, 4).omega * EPS0 * step
    loss_slope = (1 / solve(Medium(FREQ, 4, ds), n).admittance.item() - z) / ds
    return abs(er_slope / dz[0] - 1), abs(loss_slope / dz[1] - 1)


def centered(step, solver):
    """Independent real central perturbations for both material parameters."""

    def sample(er, loss):
        s = solver(Medium(FREQ, er, loss))
        return np.array([1 / s.admittance.item(), (s.flux(OUTER, 16) / s.accepted).item()])

    de, ds = 4 * step, 0.008 * step
    er = (sample(4 + de, 0.008) - sample(4 - de, 0.008)) / (2 * de)
    loss = (sample(4, 0.008 + ds) - sample(4, 0.008 - ds)) / (2 * ds)
    dz, dp = np.stack([er, loss]).T
    return dz, dp.real
