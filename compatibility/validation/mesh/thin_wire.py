"""Fixed PEC rings and direct filament-field checks for the five free-space controls."""

import csv
from dataclasses import replace
from functools import cache
import sys

import numpy as np

from antsolve.kernels import NEC2, Plan, fields

from .subdivision import refined

# Each position is a coordinate in metres along the varying Cartesian axis.
STATIONS = {
    "half": ((1, 0.127),),
    "bend": ((1, -0.127), (2, 0.127)),
    "parallel_lines": ((1, 0.127), (2, 0.127)),
    "doublet": ((2, 0.2), (4, 8.21)),
    "yagi": ((1, 0.127), (2, 0.127), (3, 0.127)),
}


def control(name, factor, spacing=None):
    model = refined(name, factor)
    if spacing is None:
        return model
    if name != "parallel_lines":
        raise ValueError("Only the paired wires have different spacing controls.")
    wires = tuple(
        replace(w, a=(*w.a[:2], spacing), b=(*w.b[:2], spacing)) if w.tag == 2 else w
        for w in model.wires
    )
    return replace(model, wires=wires)


@cache
def nodes(order):
    return np.polynomial.legendre.leggauss(order)


def dyadic(g, abc, points, order, *, centers=False):
    """E per axial source filament, via NEC-2 Part I, equations 1 and 6.

    Points and geometry are in wavelengths. The center check includes the
    observer radius in the scalar distance, as the historical matrix does.
    Physical ring locations have their own geometric offset and need none.
    Restricted to the ordinary free-space filament inside the KH cutoff.
    """
    length, direction = g.length.numpy(), g.direction.numpy()
    displacement = points[:, None, :] - g.center.numpy()
    z = np.sum(displacement * direction, axis=-1)
    perp = displacement - z[..., None] * direction
    offset = g.radius.numpy()[:, None] if centers else 0.0
    rho = np.sqrt(np.sum(perp**2, axis=-1) + offset**2)
    if np.any(rho == 0) or np.any(z**2 + rho**2 >= 1):
        raise ValueError("Requires nonzero radial distance and all centers inside one wavelength")

    # s = z + rho sinh(u) gives R = rho cosh(u), ds = R du.
    lo = np.arcsinh((-length / 2 - z) / rho)
    hi = np.arcsinh((length / 2 - z) / rho)
    panels = np.ceil((hi - lo) / 1.5).astype(int)
    step = (hi - lo) / panels
    a, b, c = (v.numpy() for v in abc)
    k = NEC2.two_pi
    x, w = nodes(order)
    contributions = np.zeros_like(displacement, dtype=complex)
    for panel in range(panels.max()):
        rows, cols = np.nonzero(panels > panel)
        for start in range(0, len(rows), 8192):
            i = rows[start : start + 8192]
            j = cols[start : start + 8192]
            du = step[i, j, None] / 2
            u = lo[i, j, None] + du * (2 * panel + 1 + x)
            r = rho[i, j, None] * np.cosh(u)
            ks = k * (z[i, j, None] + rho[i, j, None] * np.sinh(u))
            current = (
                (a[j] + c[j])[:, None]
                + b[j, None] * np.sin(ks)
                - 2 * c[j, None] * np.sin(ks / 2) ** 2
            )
            q = k * r
            weight = du * w * current * np.exp(-1j * q) / r**2
            # Expand (k^2 I + Hessian) exp(-jkR)/R against the source tangent.
            alpha = q**2 - 1 - 1j * q
            beta = 3 + 3j * q - q**2
            t = np.tanh(u)
            axial = np.sum(weight * (alpha + beta * t**2), axis=-1)
            radial = np.sum(-weight * beta * t / np.cosh(u), axis=-1)
            contributions[i, j] += (
                axial[:, None] * direction[j] + radial[:, None] * perp[i, j] / rho[i, j, None]
            )
    return -1j * NEC2.field_scale * contributions / g.wavelength.item()


def ring(model, tag, position, n=32):
    """Physical cylinder in metres. +y is radial at angle zero in every fixture."""
    wire = next(w for w in model.wires if w.tag == tag)
    direction = np.subtract(wire.b, wire.a)
    direction /= np.linalg.norm(direction)
    if direction[1] or np.count_nonzero(direction) != 1:
        raise ValueError("Wire must follow the x or z axis")
    anchor = np.array(wire.a, dtype=float)
    anchor[np.argmax(abs(direction))] = position
    angles = np.arange(n)[:, None] * (2 * np.pi / n)
    y = np.array([0.0, 1.0, 0.0])
    normal = np.cos(angles) * y + np.sin(angles) * np.cross(direction, y)
    return anchor + wire.radius * normal, normal, direction, np.cross(direction, normal)


def rms(v):
    return np.sqrt(np.mean(abs(v) ** 2))


def equation_checks(plan, diagnostic, g, abc, system, rhs, coeff):
    """Three separate sources of numerical discrepancy before surface sampling."""
    axial = []
    for order in (16, 32):
        field = dyadic(g, abc, g.center.numpy(), order, centers=True).sum(axis=1)
        axial.append(np.sum(field * g.direction.numpy(), axis=-1))
    tight = diagnostic.assemble(g, diagnostic.basis(g))
    return dict(
        segments=plan.n,
        min_length_radius=(g.length / g.radius).min().item(),
        solve_rel=((system @ coeff - rhs).norm() / rhs.norm()).item(),
        center_max_V_m=abs(axial[1] - rhs.numpy()).max(),
        center_order_max_V_m=abs(axial[1] - axial[0]).max(),
        center_tight_delta_V_m=abs(axial[1] - (tight @ coeff).numpy()).max(),
    )


def sample(plan, diagnostic, g, abc, tag, position):
    points, normal, tangent, around = ring(plan.m, tag, position)

    def project(e):
        return np.stack([e @ tangent, np.sum(e * around, axis=-1)])

    def observed(delta, operator=plan):
        e, _ = fields(g, abc, points + delta * normal, plan=operator, only="E")
        return project(e)

    e = observed(0)
    coarse, fine = [dyadic(g, abc, points / g.wavelength.item(), n) for n in (16, 32)]
    own = project(fine[:, plan.tags == tag].sum(axis=1))
    others = project(fine[:, plan.tags != tag].sum(axis=1))
    direct = own + others
    tight = observed(0, diagnostic)
    return dict(
        tag=tag,
        coordinate_m=position,
        axial_V_m=rms(e[0]),
        axial_mean_V_m=abs(e[0].mean()),
        axial_variation_V_m=rms(e[0] - e[0].mean()),
        circumf_V_m=rms(e[1]),
        own_axial_variation_V_m=rms(own[0] - own[0].mean()),
        own_circumf_V_m=rms(own[1]),
        others_circumf_V_m=rms(others[1]),
        axial_projection_delta_V_m=rms(e[0] - direct[0]),
        circumf_projection_delta_V_m=rms(e[1] - direct[1]),
        axial_tight_delta_V_m=rms(tight[0] - direct[0]),
        circumf_tight_delta_V_m=rms(tight[1] - direct[1]),
        ring_order_max_V_m=abs(direct - project(coarse.sum(axis=1))).max(),
        angle_delta_V_m=max(abs(rms(row[::2]) - rms(row)) for row in e),
        outside_1um_max_V_m=abs(observed(1e-6) - e).max(),
        outside_10nm_max_V_m=abs(observed(1e-8) - e).max(),
    )


def observations(name, factor, spacing=None):
    plan = Plan(control(name, factor, spacing))
    g = plan.geometry()
    system, rhs, coeff, abc = plan.solve(g)
    # Secondary quadrature control only. Reproject the original coefficients.
    diagnostic = Plan(plan.m, profile=replace(NEC2, romberg_tolerance=1e-8))
    checks = equation_checks(plan, diagnostic, g, abc, system, rhs, coeff)
    for tag, position in STATIONS[name]:
        yield dict(
            case=name,
            spacing_m=spacing or (0.01 if name == "parallel_lines" else ""),
            factor=factor,
            **checks,
            **sample(plan, diagnostic, g, abc, tag, position),
        )


def main():
    writer = None
    for name in STATIONS:
        for spacing in ((None, 0.02, 0.04) if name == "parallel_lines" else (None,)):
            for factor in (1, 2, 4, 8):
                for row in observations(name, factor, spacing):
                    if writer is None:
                        writer = csv.DictWriter(sys.stdout, row.keys(), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(
                        {k: f"{v:.9g}" if isinstance(v, float) else v for k, v in row.items()}
                    )


if __name__ == "__main__":
    main()
