"""Distinguish a branch in the forward model from differentiation error."""

import json
from unittest.mock import patch

import torch

from antsolve.design import PerfectGround, Point, Soil, Voltage, mesh_for, solve, wire
from antsolve.kernels import ground as kernel

from .check import _dipole, _mesh, _parts


def near_axis(h, n):
    mesh = _mesh(_dipole(h), n)

    def at(t):
        return solve(
            *_dipole(h, offset=t),
            mesh=mesh,
            frequency_hz=300e6,
            ground=Soil(13, 0.005),
            ground_model="sommerfeld",
        ).impedance_ohm

    def slope():
        t = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        z = at(t)
        (dr,) = torch.autograd.grad(z.real, t, retain_graph=True)
        (dx,) = torch.autograd.grad(z.imag, t)
        return z.item(), complex(dr.item(), dx.item())

    z, g = slope()
    rows = []
    for step in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
        plus, minus = at(step).item(), at(-step).item()
        rows.append(
            dict(step_m=step, right=_parts((plus - z) / step), left=_parts((z - minus) / step))
        )

    # Counterfactual only. Flip the transverse shift in the correction
    # while leaving the wire radius everywhere else in the solve intact.
    shift = kernel._shift

    def opposite(d, v, radius, xsn, ysn):
        return shift(d, v, -radius, xsn, ysn)

    with patch.object(kernel, "_shift", opposite):
        other, flipped = slope()
    return dict(
        height_m=h,
        cuts_per_arm=n,
        slope=_parts(g),
        opposite_shift_slope=_parts(flipped),
        opposite_shift_delta_ohm=abs(other - z),
        one_sided_ohm_m=rows,
    )


def regular(ground, model):
    """Fixed cuts on a dipole with an offset passive element."""

    def layout(x):
        size, height, radius, offset, tilt, dz = x[:6]
        a, b = Point(-0.01, 0, height), Point(0.01, 0, height)
        wires = {
            "left": wire(Point(-size / 2, 0, height), a, radius=radius),
            "right": wire(b, Point(size / 2, 0, height), radius=radius),
            "passive": wire(
                Point(-0.255, offset, height + dz - tilt),
                Point(0.265, offset, height + dz + tilt),
                radius=0.001,
            ),
        }
        return wires, Voltage(a, b)

    def measurements(x):
        hz = 300e6 if model == "sommerfeld" else x[6] * 1e6
        s = solve(*layout(x), mesh=mesh, frequency_hz=hz, ground=ground, ground_model=model)
        angle = dict(azimuth_deg=x[7], elevation_deg=x[8])
        z = s.impedance_ohm
        et, ep = s.far_field(**angle)
        return torch.stack((z.real, z.imag, et.real, ep.imag, s.gain(**angle)))

    x = torch.tensor([0.5, 0.3, 0.001, 0.16, 0.0, 0.0, 300.0, 43.0, 25.0], dtype=torch.float64)
    mesh = mesh_for(*layout(x), max_length_m=0.061)
    v = x.clone().requires_grad_(True)
    y = measurements(v)
    g = torch.stack([torch.autograd.grad(m, v, retain_graph=True)[0] for m in y])
    dx = 1e-5 * x.new_tensor([0.1, 0.1, 0.0005, 0.1, 0.1, 0.1, 300.0, 43.0, 25.0])
    fd = torch.stack(
        [
            (
                (measurements(x + d) - measurements(x - d)) / (2 * dx[i])
                if i != 6 or model != "sommerfeld"
                else torch.zeros_like(y)
            )
            for i, d in enumerate(torch.diag(dx))
        ],
        1,
    )

    def error(j):
        return ((g - j).abs() / (1 + j.abs())).amax().item()

    return dict(
        fd=error(fd),
        jacrev=error(torch.func.jacrev(measurements)(x)),
        jacfwd=error(torch.func.jacfwd(measurements)(x)),
    )


if __name__ == "__main__":
    earth = Soil(13, 0.005)
    print(
        json.dumps(
            dict(
                straight=[near_axis(0.05, 10), near_axis(0.30, 5)],
                controls=dict(
                    free=regular(None, None),
                    perfect=regular(PerfectGround(), None),
                    reflection=regular(earth, "reflection"),
                    sommerfeld=regular(earth, "sommerfeld"),
                ),
            ),
            allow_nan=False,
            indent=2,
        )
    )
