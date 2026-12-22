"""Historical EX 5 charge-discontinuity drive for a straight wire."""

import torch


def _temporary_basis(plan, g, i):
    """TBF(IS,0) after QDSRC temporarily disconnects the first end of IS.

    The ordinary wire basis includes end caps. Here the first end is open
    with ICAP=0 and the second end has one forward, identical neighbour.
    The two rows below are in segment order (IS, IS+1).
    """
    d = plan.profile.pi * g.length[i]
    s, c = torch.sin(d), torch.cos(d)
    sd, cd = 2 * s * c, c * c - s * s
    q = 4 * d * d
    omc = torch.where(d <= 0.015, ((1.3888889e-3 * q - 4.1666666667e-2) * q + 0.5) * q, 1 - cd)
    # In the equal-radius case the AP and AJ factors cancel.
    aq = -omc / (sd + cd * omc / sd)
    a = torch.stack((-torch.ones_like(d), -aq / sd))
    b = torch.stack(((s + aq * c) / cd, aq / (2 * c)))
    cosine = torch.stack(((c + aq * s) / cd, aq / (2 * s)))
    return a, b, cosine


def excitation(plan, g):
    """Return the QDSRC drive and the additive CABC correction in amperes."""
    if (
        len(plan.m.wires) != 1
        or plan.ground != -1
        or plan.ek
        or len(plan.feeds) != 1
        or not 0 < plan.feeds[0] < plan.n - 1
        or any(ld[0] != 5 for ld in plan.m.loads)
        or g.center.ndim != 2
        or g.radius.ndim != 1
        or g.wavelength.ndim
    ):
        raise ValueError(
            "EX 5 needs one interior feed on one free-space thin wire with optional LD 5"
        )
    i = plan.feeds[0]
    a, b, c = _temporary_basis(plan, g, i)
    phase = plan.profile.two_pi * g.length[i] * 0.5
    derivative = b[0] * torch.cos(phase) + c[0] * torch.sin(phase)
    scale = (torch.log(g.length[i] / g.radius[i]) - 1) * derivative * g.wavelength
    curd = -0.01666666667j * plan.voltage[i] / scale
    if not torch.isfinite(curd):
        raise ValueError("singular EX 5 normalization")

    # Assemble a single extra column without changing the ordinary matrix.
    # The same operator applies EFLD and the local ZARRAY times (A+C).
    segments = plan.idx[i : i + 2]
    column = [(segments[k : k + 1], a[k : k + 1], b[k : k + 1], c[k : k + 1]) for k in (0, 1)]
    rhs = -plan.assemble(g, column)[:, 0] * curd
    correction = tuple(
        torch.zeros_like(rhs).index_add(0, segments, values * curd * g.wavelength)
        for values in (a, b, c)
    )
    return rhs, correction


def solve(plan, g, basis, factors):
    """Return corrected (A, B, C) segment coefficients and feed current in A.

    Pass the ordinary Plan.basis and torch.linalg.lu_factor outputs. The
    starred port in NETWK samples the first endpoint of the fed segment.
    """
    rhs, correction = excitation(plan, g)
    if isinstance(factors, tuple):
        coeff = torch.linalg.lu_solve(*factors, rhs[:, None])[:, 0]
    else:
        coeff = factors.solve(rhs)
    abc = tuple(x + y for x, y in zip(plan.currents(g, basis, coeff), correction, strict=True))
    a, b, c = abc
    feed = plan.feeds
    phase = plan.profile.two_pi * g.length[feed] * 0.5
    source = a[feed] - b[feed] * torch.sin(phase) + c[feed] * torch.cos(phase)
    return abc, source
