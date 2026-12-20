"""Can a solved antenna sense where the material sits inside the same cube?"""

import torch

from ..reflector import model
from ..volume.sensitivity import recipe
from ..volume.vie import Cube
from .air import Resolution
from .automatic import impedance, _grad
from .coupling import Metal, Volume, solve
from .evidence import complex_columns, save
from .interpolate import Region, SIDE


def graded(metal, reg, field, n):
    """Real permittivity increases from 1.5 to 2.5, loss from 0.14 to 0.26."""
    c = Cube(n, SIDE, metal.k)
    chi, direction = recipe(c)

    def simulation(contrast):
        b = Volume(c, reg, field, contrast)
        return b, solve(metal, b, tol=1e-13)

    block, result = simulation(chi)
    slopes = block.material_slopes(result)
    directional = slopes @ direction
    h = 1.0e-4
    p, m = (simulation(chi + s * direction)[1].dz for s in (h, -h))
    centered = (p - m) / (2 * h)
    reverse = simulation(2 - chi.real + 1j * chi.imag)[1]
    err = ""
    if n == 4:
        material = torch.as_tensor(chi.real.copy()).requires_grad_()
        loss = torch.as_tensor(-chi.imag.copy()).requires_grad_()
        shift = torch.zeros(3, dtype=torch.float64)
        z = impedance(metal, c, reg, field, material - 1j * loss, shift)
        ds = _grad(z, material).numpy()
        dl = _grad(z, loss).numpy()
        err = max(abs(ds - slopes).max(), abs(dl + 1j * slopes).max()) / abs(slopes).max()
    return dict(
        n=n,
        parameters=2 * n**3,
        **complex_columns(dZ=result.dz, flipped=reverse.dz, slope=directional, centered=centered),
        power_W=block.watts(result),
        error=abs(directional / centered - 1),
        max_autograd_error=err,
    )


if __name__ == "__main__":
    m = Resolution(wire=1, plate=8).assemble()
    reg = Region(10)
    metal = Metal(m)
    samples = model.electric(m, reg.points, order=8)
    rows = [graded(metal, reg, samples, n) for n in (4, 8, 12)]
    save("graded.csv", rows)
    print(rows[-1])
