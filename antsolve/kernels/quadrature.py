"""Historical variable-width Romberg quadrature for wire fields."""

import torch


def integrate(z, rho, h, diagonal, profile, *, magnetic=False):
    """Evaluate INTX or HFK with lengths in wavelengths and exp(-jkr) convention.

    Each point pair advances independently through the same 3- and 5-point
    tests. The electric self term integrates half a segment with 1/r removed.
    The magnetic integral includes the HFK normalization.
    """
    k = profile.two_pi
    shape = z.shape
    diag = torch.broadcast_to(diagonal, shape)
    radius_k = k * rho
    offset = k * z
    half = torch.broadcast_to(k * h, shape)
    span = torch.where(diag, half, 2 * half)
    end = span - half
    pos = -half
    step = span
    score = torch.zeros_like(pos)
    total = torch.zeros_like(pos, dtype=torch.complex128)
    min_step = span / profile.romberg_limit

    def sample(x):
        r = torch.sqrt(radius_k**2 + (x - offset) ** 2)
        if magnetic:
            # GH
            return (1 + 1j * r) * torch.exp(-1j * r) / r**3
        # GF uses a short series on the self segment at small kr.
        c = torch.cos(r)
        regular = torch.where(
            r < 0.2,
            r * (-0.5 + r**2 * (4.16666667e-2 - r**2 * 1.38888889e-3)),
            (c - 1) / r,
        )
        return torch.where(diag, regular, c / r) - 1j * torch.sin(r) / r

    def good(a, b):
        scale = torch.maximum(abs(b.real), abs(b.imag))
        error = torch.maximum(abs((a - b).real), abs((a - b).imag))
        return (scale < 1e-37) | (error <= profile.romberg_tolerance * scale)

    active = span > 0
    while bool(active.any()):
        width = torch.minimum(end - pos, step)
        edge = sample(pos) + sample(pos + width)
        mid = sample(pos + width / 2)
        three = (edge + 4 * mid) / 6
        early = good((edge + 2 * mid) / 4, three)
        quarters = sample(pos + width / 4) + sample(pos + 3 * width / 4)
        refined = (edge + 2 * mid + 4 * quarters) / 12
        five = (16 * refined - three) / 15
        accept = active & (early | good(refined, five) | (step <= min_step))
        total = total + torch.where(accept, width * torch.where(early, three, five), 0j)
        pos = torch.where(accept, pos + width, pos)
        score = torch.where(accept, score + 1 + early, 0)
        grow = (score >= 4) & (step < span)
        step = torch.where(accept, torch.where(grow, step * 2, step), step / 2)
        score = torch.where(grow, 1, score)
        active = (end - pos) > min_step / 10
    if magnetic:
        return total * radius_k * 0.5
    return torch.where(diag, 2 * (total + torch.asinh(half / radius_k)), total)
