"""NEC-2 image coefficients for radial screens and two-media ground.

Use the ground impedance rather than permittivity in the Fresnel formulas
because a radial screen can give zero impedance on the axis. All distances
within the field calculation are in wavelengths.
"""

import torch


def _coefficients(impedance, cosine):
    """TM and TE coefficients before subtracting the source image."""
    root = torch.sqrt(1 - impedance.square() * (1 - cosine.square()))
    a = impedance * root
    b = impedance * cosine
    return (cosine - a) / (cosine + a), (root - b) / (root + b)


def _soil(plan, wave):
    if plan.ground == 1:
        return torch.zeros_like(wave, dtype=torch.complex128)
    eps, sigma = plan.soil
    return 1 / torch.sqrt(eps - 1j * plan.profile.soil_loss * sigma * wave)


def _screen(plan, wave, distance, *, far):
    """EFLD/HSFLD and FFLD use different radial offsets and boundary tests."""
    screen = plan.m.screen
    width = screen.count * screen.radius / wave
    if far:
        inside = distance <= screen.length / wave
        rho = distance + width
    else:
        rho = torch.sqrt(distance.square() + width.square())
        inside = rho <= screen.length / wave
    wire = 1j * plan.profile.screen_scale / screen.count * rho * torch.log(rho / width)
    soil = _soil(plan, wave)
    return inside, wire * soil / (plan.profile.eta * soil + wire)


def image(plan, g, cosine, displacement, centers):
    """EFLD and HSFLD use the specular point on the z=0 plane."""
    wave = g.wavelength[..., None, None]
    source = centers[..., None, :, :]
    ratio = source[..., 2:] / displacement[..., 2:]
    point = source[..., :2] + ratio * displacement[..., :2]
    distance = torch.linalg.vector_norm(point, dim=-1)
    inside, impedance = _screen(plan, wave, distance, far=False)
    return _coefficients(torch.where(inside, impedance, _soil(plan, wave)), cosine)


def far(plan, g, theta, phi, mode, cliff):
    """FFLD applies a per-segment reflection and phase before summation.

    A linear cliff uses signed x. A circular cliff uses radius in the
    xy plane. Where the screen applies, it supersedes the second medium.
    """
    wave = g.wavelength[..., None, None]
    cosine = torch.cos(theta)[..., None]
    x, y, z = g.center[..., None, :, :].unbind(-1)
    dr = z * torch.tan(theta)[..., None]
    dx = x + dr * torch.cos(phi)[..., None]
    if mode != 2:
        dy = y + dr * torch.sin(phi)[..., None]
        radial = torch.linalg.vector_norm(torch.stack((dx, dy), -1), dim=-1)

    impedance = _soil(plan, wave)
    phase = 1.0
    if mode != 4:
        distance = dx if mode in (2, 5) else radial
        past = distance >= cliff.distance / wave
        eps = cliff.permittivity - 1j * plan.profile.soil_loss * cliff.conductivity * wave
        impedance = torch.where(past, torch.sqrt(1 / eps), impedance)
        extra = -2 * plan.profile.two_pi * cliff.height * cosine / wave
        phase = torch.where(past, torch.exp(1j * extra), 1.0)
    if mode >= 4:
        inside, surface = _screen(plan, wave, radial, far=True)
        impedance = torch.where(inside, surface, impedance)
        if mode != 4:
            phase = torch.where(inside, 1.0, phase)
    tm, te = _coefficients(impedance, cosine)
    return phase * tm, phase * te
