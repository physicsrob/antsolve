"""Static cylindrical dielectric added to the charge part of the wire kernel."""

import numpy as np
from scipy import special

# Jiao et al. (2001) Fig. 7. Lengths in metres.
LENGTH, METAL, OUTER, EPS = 0.2032, 0.315e-3, 1.85e-3, 2.3
RATIO = OUTER / METAL


def local(d, eps):
    """Long axial wavelength limit of the correction, in 2 pi epsilon0 units."""
    return (1 / eps - 1) * np.log(d)


def bare(x):
    return special.i0e(x) * special.k0e(x)


def _ratio(x, d, eps):
    """Ratio of the I and K contributions in the annulus at metal radius."""
    y = x * d
    t = (eps - 1) / (eps * special.i1e(y) / special.k1e(y) + special.i0e(y) / special.k0e(y))
    return t * special.i0e(x) / special.k0e(x) * np.exp(-2 * (y - x))


def sheet(x, d, eps):
    """Potential at r=a from unit line charge, x=|p|a>0, d=b/a, e^(+jwt)."""
    t = _ratio(x, d, eps)
    a = special.i1e(x) / special.i0e(x)
    b = special.k1e(x) / special.k0e(x)
    return (1 + t) / (x * (a + eps * b + (1 - eps) * t * a))


def field(x, d, eps, r):
    """Potential and radial derivative for a <= r <= b. Length unit a."""
    t = _ratio(x, d, eps)
    s = sheet(x, d, eps) / (1 + t)
    y = r * x
    # Factor the growing wave at the point of observation to avoid overflow.
    decay = np.exp(x - y)
    a = _ratio(y, d / r, eps)
    kval = decay * special.k0e(y) / special.k0e(x)
    return s * kval * (1 + a), s * kval * x * (
        -special.k1e(y) / special.k0e(y) + a * special.i1e(y) / special.i0e(y)
    )


def sensitivities(x, d, eps, order=48):
    """Variational permittivity/outer-radius derivatives and radial heat."""
    # Volume integration of the actual layer field. Scale the integration
    # interval to the decay length for rapidly varying axial charge.
    t, weight = special.roots_legendre(order)
    h = np.minimum(d - 1, 24 / x) / 2
    r = 1 + h[..., None] * (1 + t)
    v, dv = field(x[..., None], d, eps, r)
    volume = (h[..., None] * r) * weight
    axial = x[..., None] * v
    deps = -np.sum((dv**2 + axial**2) * volume, axis=-1)
    heat = -eps.imag * np.sum((abs(dv) ** 2 + abs(axial) ** 2) * volume, axis=-1)
    at_b, radial = field(x, d, eps, d)
    dd = -(eps - 1) * d * ((x * at_b) ** 2 + eps * radial**2)
    return deps, dd, heat


def charge_energy(intervals, terminal=True, cutoff=2048):
    """Rayleigh quotient of the charge on an actual Antsolve trial spline."""
    import torch

    from antsolve.solvers import ends, sinusoidal
    from antsolve.solvers.kernels import _wire_plan
    from antsolve.solvers.problem import Sampling, Wires

    points = tuple(torch.tensor([0, 0, z], dtype=torch.float64) for z in (0.0, LENGTH))
    wire = Wires(points, ((0, 1),), (torch.tensor(METAL, dtype=torch.float64),))
    cuts = ends.graded(wire, Sampling((intervals,), (1,) * intervals), False, ())
    plan, g = _wire_plan(wire, cuts, 299.8e6 * 0.435 / LENGTH, integrated=True)
    column = 0 if terminal else plan.n // 2
    spline = sinusoidal.open_trial(plan, g)[:, :, column].real.numpy()
    used = (spline != 0).any(axis=1)
    _, b, c = spline[used].T
    length = g.length[used].numpy()
    span = length.sum()
    width = length / span
    center = width.cumsum() - width / 2
    k = sinusoidal.K * span

    # Transform df/ds analytically on the unit support. The spatial norm
    # includes the full tail and is independent of the Fourier quadrature.
    t, weight = special.roots_legendre(16)
    angle = k * width[:, None] * t / 2
    derivative = k * (b[:, None] * np.cos(angle) - c[:, None] * np.sin(angle))
    norm = width @ (derivative**2 @ weight) / 2

    # Fourth-power nodes near the origin resolve the logarithmic singularity.
    u = (1 + t) / 2
    q = np.r_[8 * u**4, (np.arange(12, cutoff, 8)[:, None] + 4 * t).ravel()]
    w = np.r_[16 * weight * u**3, np.tile(4 * weight, cutoff // 8 - 1)]
    plus = np.sinc((q[:, None] + k) * width / (2 * np.pi))
    minus = np.sinc((q[:, None] - k) * width / (2 * np.pi))
    moment = k * width / 2 * (b * (plus + minus) + 1j * c * (plus - minus))
    density = abs((moment * np.exp(1j * q[:, None] * center)).sum(axis=1)) ** 2
    measure = density * w / (np.pi * norm)
    radius = METAL / (span * float(g.wavelength))
    x = q * radius
    free = measure @ bare(x)
    return dict(
        intervals=intervals,
        basis="rim" if terminal else "centre",
        support_over_a=1 / radius,
        bare=free,
        local=free + local(RATIO, EPS),
        nonlocal_sheet=measure @ sheet(x, RATIO, EPS),
        tail_bound=(1 - measure.sum()) / (cutoff * radius),
    )


def transition(h_over_a, cutoff=2048):
    """Counterexample to masking the static kernel at a stripped end.

    Unit triangular current on [-h,h], metal radius a. Jacket at z<0.
    Fourier transforms of the left and full derivatives are analytic.
    """
    t, weight = special.roots_legendre(16)
    u, low = special.roots_legendre(96)
    u = (1 + u) / 2
    q = np.r_[8 * u**4, (np.arange(12, cutoff, 8)[:, None] + 4 * t).ravel()]
    w = np.r_[16 * low * u**3, np.tile(4 * weight, cutoff // 8 - 1)]
    left = np.sinc(q / (2 * np.pi)) ** 2
    both = 4 * np.sin(q / 2) ** 2 * left
    x = q / h_over_a
    measure = w / (np.pi * h_over_a)
    free, coated = bare(x), sheet(x, RATIO, EPS)
    base = measure @ (free * both)
    return dict(
        h_over_a=h_over_a,
        bare=base,
        uniform=measure @ (coated * both),
        masked=base + measure @ ((coated - free) * left),
    )
