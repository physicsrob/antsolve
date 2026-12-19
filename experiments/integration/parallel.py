"""Endpoint integrals for parallel wires and the first variation of relative tilt.

All coordinates are in radians. See derivation.md for the mixed primitives.
"""

from math import factorial

import torch


def moments(x, b2, r, degree, *, tilt=False):
    """Primitives of G and of Phi = G'(r)/r, using moments of powers of r."""
    w = torch.asinh(x / b2.sqrt())
    p = torch.complex(w, -x)
    phi = -x / (b2 * r) if tilt else None
    m0, m1 = w, x
    power = r
    for j in range(2, degree + 1):
        m = (x * power + (j - 1) * b2 * m0) / j
        c = (-1j) ** j / factorial(j)
        p = p + c * m
        if tilt:
            phi = phi + (j - 1) * c * m0
        m0, m1 = m1, m
        power = power * r
    return p, phi, w


def ein(z, degree):
    """Entire part of Ei(-iz), omitting the logarithm and integration constant."""
    y = 0
    for j in range(degree, 0, -1):
        y = (y + (-1j) ** j / (j * factorial(j))) * z
    return y


def harmonics(x, r, w, phase, degree):
    """Primitives of cos(x-z) G and sin(x-z) G where phase = exp(-iz)."""
    # Combine the logarithms before adding the small regular terms.
    positive = -phase * ein(r - x, degree)
    negative = phase.conj() * ein(r + x, degree)
    return phase.real * w + (positive + negative) / 2, phase.imag * w + (positive - negative) / (2j)


def _product(x, y):
    """Product and its rounding residual (Dekker split for float64)."""

    def split(z):
        big = 134217729.0 * z
        high = big - (big - z)
        return high, z - high

    value = x * y
    xh, xl = split(x.detach())
    yh, yl = split(y.detach())
    low = ((xh * yh - value.detach()) + xh * yl + xl * yh) + xl * yl
    return value, low


def _sum(x, y):
    """Sum and its rounding residual (TwoSum)."""
    value = x + y
    v = value.detach()
    b = v - x.detach()
    return value, (x.detach() - (v - b)) + (y.detach() - b)


def corner_separation(delta, u, v, S, T):
    """Point charges need the actual vector between endpoints.

    At a joint a displacement error e can change the slope by e / a**3.
    Recover rounding residuals in the four sums only. The exact differential
    is the ordinary product and sum rule, so the residuals carry no tangent.
    """
    su, ds = _product(S[:, None], u)
    tv, dt = _product(T[:, None], v)
    side = S.new_tensor([-1.0, 1.0])
    i = side[:, None, None]
    j = side[None, :, None]
    legs, err = _sum(i * su[:, None, None], -j * tv[:, None, None])
    d, shift = _sum(delta[:, None, None], legs)
    return d + (i * ds[:, None, None] - j * dt[:, None, None] + err + shift)


def corner_green(delta, u, v, S, T, radius):
    return _green(corner_separation(delta, u, v, S, T), radius)


def _green(d, radius):
    r = (d.square().sum(-1) + radius[:, None, None].square()).sqrt()
    return torch.exp(-1j * r) / r


def _corners(f):
    return (f[:, 1, 1] - f[:, 1, 0]) - (f[:, 0, 1] - f[:, 0, 0])


def _sine_cosine(t):
    return t.sin(), t.cos(), -2 * (t / 2).sin().square()


def _tilt(x, b2, r, green, primitives, receiver, source):
    """Corner primitives for t Phi apart from the shared charge product.

    h, C and D integrate Phi times 1, cos(s-t) and sin(s-t).
    XC and XD integrate the two oscillatory functions times x Phi.
    """
    p, c, d, h, wave = primitives
    a, ca = receiver
    t, b, cb = source
    cosine, sine = ca * cb + a * b, a * cb - ca * b
    C = -wave * ((x / r) * cosine + 1j * sine) / b2
    D = wave * (1j * cosine - (x / r) * sine) / b2
    XC, XD = green * cosine + d, green * sine - c
    # Primitives of g(t) Phi with s fixed (up to a minus sign)
    # and of f(s) Phi with t fixed, for sin and cos respectively.
    gs, gc = a * C - ca * D, ca * C + a * D
    fs, fc = b * C + cb * D, cb * C - b * D
    tx = (x + t) * h - green
    tc, td = (x + 2 * t) * C - XC, (x + 2 * t) * D - XD
    q = x * h - green
    constant = -t * q - (x * q - p) / 2
    sin0 = ca * tx - a * h + fs
    cos0 = -a * tx - ca * h + fc
    zero_sin = (b - t * cb) * h - gs
    zero_cos = (cb + t * b) * h - gc
    ss = (fs * b - a * gs - td) / 2
    sc = (fs * cb - a * gc + tc) / 2
    cs = (fc * b - ca * gs - tc) / 2
    cc = (fc * cb - ca * gc - td) / 2
    # Change from cos to cos - 1 on both axes.
    entries = (
        constant,
        zero_sin,
        zero_cos - constant,
        sin0,
        ss,
        sc - sin0,
        cos0 - constant,
        cs - zero_sin,
        cc - cos0 - zero_cos + constant,
    )
    return torch.stack(entries, dim=-1)


def parallel(delta, u, v, S, T, radius, *, degree=30, defer=None):
    """3 x 3 ordered reaction for each pair of parallel or antiparallel wires.

    The straight-wire projection experiment can defer selected corner
    products until after transforming to the connected basis.
    """
    sign = (u * v).sum(-1).sign()
    z = (u * delta).sum(-1, keepdim=True)
    side = z.new_tensor([-1.0, 1.0])
    s, t = S[:, None, None] * side[:, None], T[:, None, None] * side
    z = z[..., None]
    # Project from the nearest corner. At contact z+s-t discards
    # the small axial separation, amplified by the derivative of G.
    forward = v * sign[:, None]
    separation = corner_separation(delta, u, forward, S, T)
    x = (separation * u[:, None, None, :]).sum(-1)
    nearest = x.detach().abs().flatten(1).argmin(-1)
    i = torch.arange(len(x), device=x.device)
    anchor = separation.flatten(1, 2)[i, nearest]
    # Remove motion due to relative tilt from the base frame. The
    # independent q_tilt term below handles that derivative exactly once.
    transverse = (
        anchor - x.flatten(1)[i, nearest, None] * u + t[i, 0, nearest % 2, None] * (forward - u)
    )
    b2 = (transverse.square().sum(-1) + radius.square())[:, None, None]
    r = (x.square() + b2).sqrt()
    wave = torch.exp(-1j * r)
    green = wave / r
    p, h, w = moments(x, b2, r, degree, tilt=True)
    # Subtract the irrelevant constant before corner differences. This is
    # x P - i (exp(-ir) - 1), including a stable evaluation of cos(r)-1.
    q = x * p + torch.complex(wave.imag, 2 * (r / 2).sin().square())
    c, d = harmonics(x, r, w, torch.exp(-1j * z), degree)
    a, ca, cm = _sine_cosine(s)
    b, cb, cn = _sine_cosine(t)
    rows = (
        -q,
        -cb * p,
        b * p + q,
        ca * p,
        -d,
        c - ca * p,
        -a * p + q,
        -c + cb * p,
        -d + (a - b) * p - q,
    )
    result = torch.stack(rows, dim=-1)
    # At parallelism q_tilt = 0. Its derivative captures a relative rotation,
    # including when the receiving wire rather than the source rotates.
    q_tilt = ((forward - u) * transverse).sum(-1)[:, None, None]
    tilt = _tilt(x, b2, r, green, (p, c, d, h, wave), (a, ca), (t, b, cb))
    result = result - q_tilt[..., None] * tilt
    # The Cartesian endpoint distances already include the tilt derivative.
    left = torch.stack((torch.ones_like(a), a, cm), -1)
    right = torch.stack((torch.ones_like(b), b, cn), -1)
    trace = left[..., :, None] * right[..., None, :]
    tips = _green(separation, radius)
    if defer is not None:
        tips = tips.masked_fill(defer, 0)
    result = _corners(result.unflatten(-1, (3, 3)) - trace * tips[..., None, None])
    parity = torch.stack((sign, torch.ones_like(sign), sign), -1)
    return result * parity[:, None, :]
