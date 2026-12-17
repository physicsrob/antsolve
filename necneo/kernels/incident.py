"""Historical ETMNS plane-wave excitation of wire and surface equations."""

from dataclasses import dataclass
import math

import torch

from .profile import NEC2
from .wire import dot


@dataclass(frozen=True, slots=True)
class PlaneWave:
    """One EX 1, 2 or 3 incidence. Angles are degrees and axial_ratio is EX F6."""

    kind: int
    theta: float
    phi: float
    eta: float
    axial_ratio: float

    def __post_init__(self):
        if self.kind not in (1, 2, 3):
            raise ValueError("expected EX 1, 2 or 3")
        if not all(map(math.isfinite, (self.theta, self.phi, self.eta, self.axial_ratio))):
            raise ValueError("nonfinite plane-wave parameter")


def _reflection(ground, soil, wavelength, sine, cosine, profile):
    if ground == 1:
        return -1, -1
    if ground not in (0, 2):
        raise ValueError("unsupported ground model")
    # The incident fields use the same local reflection factors for GN 0
    # and GN 2. The SOMNEC table affects the interaction matrix separately.
    eps, sigma = soil
    loss = (
        torch.full_like(wavelength, sigma) if sigma < 0 else -sigma * wavelength * profile.soil_loss
    )
    z = 1 / torch.sqrt(torch.complex(torch.full_like(wavelength, eps), loss))
    root = torch.sqrt(1 - z * z * sine * sine)
    horizontal = (z * cosine - root) / (z * cosine + root)
    vertical = -(cosine - z * root) / (cosine + z * root)
    return vertical, horizontal


def plane_rhs(wave: PlaneWave, geometry, surface, ground, soil, profile=NEC2) -> torch.Tensor:
    """Return N electric tests followed by 2M magnetic tests as complex128.

    Wire and patch centers are in wavelengths. Each patch contributes rows
    in T2, T1 order with the signed orientation carried by surface.tests.
    """
    angles = (
        torch.as_tensor(
            (wave.theta, wave.phi, wave.eta), dtype=torch.float64, device=geometry.center.device
        )
        * profile.radians_per_degree
    )
    st, sp, se = torch.sin(angles).unbind()
    ct, cp, ce = torch.cos(angles).unbind()
    direction = torch.stack((-st * cp, -st * sp, -ct))
    p = torch.stack((ct * cp * ce - sp * se, ct * sp * ce + cp * se, -st * ce))
    q = torch.linalg.cross(direction, p)

    # EX 2 is right-handed and EX 3 left-handed in NEC's exp(+jwt) convention.
    ellipticity = (0j, -1j, 1j)[wave.kind - 1] * wave.axial_ratio
    electric = p + ellipticity * q
    magnetic = q - ellipticity * p

    def project(k, e, h):
        phase = torch.exp(-1j * profile.two_pi * dot(geometry.center, k))
        wires = -dot(geometry.direction, e) * phase
        if surface is None:
            return wires
        phase = torch.exp(-1j * profile.two_pi * dot(surface.center, k))
        patches = -dot(surface.tests, h) * (phase * profile.incident_admittance)[:, None]
        return torch.cat((wires, patches.flatten()))

    direct = project(direction, electric, magnetic)
    if ground == -1:
        return direct
    rv, rh = _reflection(ground, soil, geometry.wavelength, st, ct, profile)
    transverse = torch.stack((-sp, cp, torch.zeros_like(sp)))
    flip = direction.new_tensor((1, 1, -1))
    reflected_e = flip * (rv * electric + (rh - rv) * dot(electric, transverse) * transverse)
    reflected_h = -flip * (rh * magnetic + (rv - rh) * dot(magnetic, transverse) * transverse)
    return direct + project(direction * flip, reflected_e, reflected_h)
