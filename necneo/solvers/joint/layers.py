"""Fixed planar dielectric layers for Modern's surface solver."""

from dataclasses import dataclass
from math import isfinite

from ...design.physical import Soil, _real
from .types import K_PER_HZ


@dataclass(frozen=True, slots=True)
class GroundLayer:
    """One isotropic, nonmagnetic slab parallel to the xy plane.

    Give its thickness in metres, relative permittivity and conductivity
    in S/m. Zero thickness omits the slab. Air is (epsilon_r=1, sigma=0).
    """

    thickness_m: float
    epsilon_r: float
    conductivity_s_per_m: float = 0.0

    def __post_init__(self):
        for name in ("thickness_m", "epsilon_r", "conductivity_s_per_m"):
            object.__setattr__(self, name, _real(getattr(self, name), f"layer {name}"))
        if self.thickness_m < 0 or self.epsilon_r < 1 or self.conductivity_s_per_m < 0:
            raise ValueError(
                "a ground layer needs nonnegative thickness and conductivity "
                "and relative permittivity of at least 1"
            )


@dataclass(frozen=True, slots=True)
class LayeredGround:
    """Laterally infinite slabs in order from z=0 down to a Soil half-space.

    Keep all sources and probes in air at z>0. Relative permittivity must
    be nondecreasing with depth. High-index guiding films would require
    resolving additional poles in the evanescent spectrum.
    """

    layers: tuple[GroundLayer, ...]
    substrate: Soil

    def __post_init__(self):
        if not isinstance(self.substrate, Soil) or self.substrate.epsilon_r < 1:
            raise ValueError("layered ground needs a Soil substrate with epsilon_r >= 1")
        if not isinstance(self.layers, (tuple, list)) or not all(
            isinstance(s, GroundLayer) for s in self.layers
        ):
            raise ValueError("give GroundLayer objects in order from top to bottom")
        object.__setattr__(self, "layers", tuple(self.layers))
        below = self.substrate.epsilon_r
        for layer in reversed(self.layers):
            if layer.thickness_m:
                if layer.epsilon_r > below:
                    raise ValueError(
                        "ground epsilon_r must be nondecreasing with depth "
                        "to exclude dielectric waveguides"
                    )
                below = layer.epsilon_r


@dataclass(frozen=True, slots=True)
class _Stack:
    """Frequency-specific substrate and (permittivity, k0 * thickness) pairs."""

    substrate: complex
    layers: tuple[tuple[complex, float], ...]


def _ground(ground, frequency_hz):
    """Convert fixed material data once, preserving the homogeneous limits."""
    scale = 59.96 * (299.8e6 / frequency_hz)

    def material(medium):
        eps = complex(medium.epsilon_r, -scale * medium.conductivity_s_per_m)
        if eps.real < 1 or not isfinite(eps.imag):
            raise ValueError("surface ground needs finite permittivity with real part at least 1")
        return eps

    if isinstance(ground, Soil):
        return material(ground)
    substrate = material(ground.substrate)
    stack = []
    for layer in reversed(ground.layers):
        if not layer.thickness_m:
            continue
        eps = material(layer)
        if not stack and eps == substrate:
            continue
        depth = layer.thickness_m * (frequency_hz * K_PER_HZ)
        if stack and eps == stack[-1][0]:
            depth += stack.pop()[1]
        if not 0 < depth < float("inf"):
            raise ValueError("ground layer electrical thickness outside numerical range")
        stack.append((eps, depth))
    return _Stack(substrate, tuple(reversed(stack))) if stack else substrate
