"""Power accounting for fixed filament currents. Research controls in theory.md."""

import argparse
import csv
from pathlib import Path

import numpy as np

from antsolve.kernels import NEC2, Plan

from .drive import drives
from .evaluate import sphere
from .fixtures import cases
from .subdivision import refined
from .thin_wire import dyadic, nodes

# Coordinates in wavelengths. Use the same k and eta in the three field integrals.
K = NEC2.two_pi
ETA = NEC2.eta
E_SCALE = ETA / (4 * np.pi * K * NEC2.field_scale)


def spectrum(g, abc, order, straight):
    """Independent Fourier integrals over directions and the interior unit ball."""
    h, c, u = g.length.numpy(), g.center.numpy(), g.direction.numpy()
    a, b, d = (v.numpy() for v in abc)
    theta, phi, w = sphere(order)
    n = np.column_stack((np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)))
    phase, p = K * (n @ c.T), n @ u.T
    x = K * h / (2 * np.pi)

    def density(t):
        # ∫ I(s) exp(ik t n·r) ds on each segment, then sum the vectors.
        plus = np.sinc(x * (t * p + 1))
        minus = np.sinc(x * (t * p - 1))
        mean = a * np.sinc(x * t * p) + d * (plus + minus) / 2 + b * (plus - minus) / (2j)
        f = (h * mean * np.exp(1j * t * phase)) @ u
        q = np.sum(abs(f) ** 2, axis=1) - t**2 * abs(np.sum(f * n, axis=1)) ** 2
        return w * (ETA * K**2 / (32 * np.pi**2)) * q

    far = density(1)
    ka = K * g.radius[0].item()
    if not np.all(g.radius.numpy() == g.radius[0].item()):
        raise ValueError("Unit-ball integral requires equal radii")
    # Bounds on P_far - P_T using the uniform 3-ball average (theory.md).
    t, weights = nodes(order)
    upper = (ka**2 / 6) * sum(
        1.5 * weight * r**2 * density(r).sum()
        for r, weight in zip((1 + t) / 2, weights, strict=True)
    )
    lower = (1 - ka**2 / 8) * upper
    bessel = None
    if straight:
        # 1-J0 is the azimuthal mean of 1-cos(ka n_x) for a z-directed dipole.
        bessel = far @ (2 * np.sin(ka * n[:, 0] / 2) ** 2)
    return far.sum(), lower, upper, bessel


def magnetic(g, abc, points, order):
    """H_phi on a cylinder around collinear +z filaments, observed at y=0, x>0."""
    rho = points[:, :1]
    z = points[:, 2, None] - g.center.numpy()[:, 2]
    h = g.length.numpy() / 2
    lo, hi = np.arcsinh((-h - z) / rho), np.arcsinh((h - z) / rho)
    panels = np.ceil((hi - lo) / 1.5).astype(int)
    step = (hi - lo) / panels
    a, b, c = (v.numpy() for v in abc)
    x, w = nodes(order)
    total = np.zeros_like(z, dtype=complex)
    # Integrate -dG/drho using s=z+rho*sinh(u), ds=R du.
    for panel in range(panels.max()):
        i, j = np.nonzero(panels > panel)
        du = step[i, j, None] / 2
        u = lo[i, j, None] + du * (2 * panel + 1 + x)
        r = rho[i] * np.cosh(u)
        ks = K * (z[i, j, None] + rho[i] * np.sinh(u))
        current = a[j, None] + b[j, None] * np.sin(ks) + c[j, None] * np.cos(ks)
        curl = rho[i] * (1 + 1j * K * r) * np.exp(-1j * K * r) / r**2
        total[i, j] += np.sum(du * w * current * curl, axis=1)
    return total.sum(axis=1) / (4 * np.pi * g.wavelength.item())


def ends(g, abc, order):
    """Close the side at radius a with two extra strips and two disks one a beyond each tip."""
    x, w = nodes(order)
    a = g.radius[0].item()
    q, dq = a * (1 + x) / 2, a * w / 2
    total = 0
    for sign, i in ((-1, 0), (1, -1)):
        tip = (g.center[i, 2] + sign * g.length[i] / 2).item()
        points = np.vstack(
            (
                np.column_stack((q * 0 + a, q * 0, tip + sign * q)),
                np.column_stack((q, q * 0, q * 0 + tip + sign * a)),
            )
        )
        e = E_SCALE * dyadic(g, abc, points, order).sum(axis=1)
        h = magnetic(g, abc, points, order)
        s = (e * h.conj()[:, None]).real / 2
        total += dq @ (-a * s[:order, 2] + sign * q * s[order:, 0])
    return total * 2 * np.pi * g.wavelength.item() ** 2


def account(plan, g, abc, order, *, straight=False):
    """Return power terms, optional dipole tube fluxes and signed variation per segment in W."""
    if plan.m.ek or plan.m.loads or plan.m.ground != -1:
        raise ValueError("Expected ordinary unloaded free-space wires")
    h, radius = g.length.numpy(), g.radius.numpy()
    center, direction = g.center.numpy(), g.direction.numpy()
    if straight and not (np.all(direction[:, 2] == 1) and np.all(center[:, :2] == 0)):
        raise ValueError("Tube control requires a wire along +z")
    wave = g.wavelength.item()
    voltage = plan.voltage.numpy()
    drive = voltage != 0
    applied = voltage / (wave * h)
    a, b, c = (v.numpy() for v in abc)
    mid = a + c
    mean = a + c * np.sinc(K * h / (2 * np.pi))

    def axial(s):
        p = center + direction * s[:, None]
        e = dyadic(g, abc, p, order, centers=True).sum(axis=1)
        return E_SCALE * np.sum(e * direction, axis=1)

    e0 = axial(0 * h)
    line, variation, side = np.zeros((3, plan.n))
    # Resolve the wire radius at every endpoint. Each node gives one test per segment.
    x, w = nodes(order)
    extent = np.arcsinh(h / (2 * radius))
    panels = int(np.ceil(max(extent) / 3.5))
    points = (np.arange(panels)[:, None] + (x + 1) / 2).ravel() / panels
    for t, wt in zip(points, np.tile(w, panels) / (2 * panels), strict=True):
        v = extent * t
        ds = wave * radius * np.cosh(v) * extent * wt
        for sign in (-1, 1):
            s = sign * (h / 2 - radius * np.sinh(v))
            current = a + b * np.sin(K * s) + c * np.cos(K * s)
            e = axial(s)
            line -= ds * (current.conj() * e).real / 2
            variation -= ds * (current.conj() * (e - e0)).real / 2
            if straight:
                p = np.column_stack((radius, 0 * h, center[:, 2] + s))
                hp = magnetic(g, abc, p, order)
                side -= ds * np.pi * radius * wave * (hp.conj() * e).real

    far, lower, upper, bessel = spectrum(g, abc, order, straight)
    port = np.vdot(mid, voltage).real / 2
    terms = dict(
        operator_W=far - line.sum(),
        variation_drive_W=variation[drive].sum(),
        variation_passive_W=variation[~drive].sum(),
        center_W=-np.vdot(mean, h * wave * (e0 + applied)).real / 2,
        averaging_W=np.vdot(mean - mid, voltage).real / 2,
    )
    power = dict(
        accepted_W=port,
        far_W=far,
        **terms,
        closure_W=far - port - sum(terms.values()),
        spectral_lower_W=lower,
        spectral_upper_W=upper,
        abs_passive_variation_W=abs(variation[~drive]).sum(),
    )
    if not straight:
        return power, None, variation
    first = np.flatnonzero(drive)[0]
    edge = axial(-h / 2)[first]
    cap = ends(g, abc, order)
    tube = dict(
        bessel_W=bessel,
        operator_minus_bessel_W=terms["operator_W"] - bessel,
        edge_drive_V_m=abs(edge + applied[first]),
        edge_passive_V_m=abs(edge),
        edge_bound_V_m=abs(applied[first]) / 2,
        drive_side_W=side[drive].sum(),
        passive_side_W=side[~drive].sum(),
        ends_W=cap,
        tube_minus_far_W=side.sum() + cap - far,
    )
    return power, tube, variation


def doublet_regions(plan, g, variation):
    """Same two one-metre portions per pair around the top joints and bottom bridge."""
    x, _, z = (g.center * g.wavelength).numpy().T
    arms = np.isin(plan.tags, (1, 2))
    line = np.isin(plan.tags, (3, 4))
    return dict(
        arm_joint_W=variation[arms & (abs(x) < 1)].sum(),
        line_joint_W=variation[line & (z > 14)].sum(),
        line_feed_W=variation[line & (z < 2)].sum(),
        remaining_arms_W=variation[arms & (abs(x) >= 1)].sum(),
        remaining_line_W=variation[line & (2 <= z) & (z <= 14)].sum(),
    )


def treatments(name, original):
    if name == "half":
        for factor, drive, model in drives(name):
            yield factor, drive, 0, model
    else:
        yield 1, "single", 0, original
        if name == "doublet":
            for group in (1, 11, 24):
                yield 1, "single", group, refined(name, selected=(group,))


def observations():
    for name, original in cases().items():
        for factor, drive, split, model in treatments(name, original):
            plan = Plan(model)
            g = plan.geometry()
            abc = plan.solve(g)[-1]
            for scale in ((1, 2) if name == "half" and factor == 1 else (1,)):
                for order in (16, 32):
                    key = dict(
                        case=name,
                        factor=factor,
                        drive=drive,
                        split=split,
                        current_scale=scale,
                        order=order,
                    )
                    current = tuple(scale * v for v in abc)
                    power, tube, variation = account(
                        plan, g, current, order, straight=name == "half"
                    )
                    yield "theory", key, power
                    if tube:
                        yield "theory-cylinder", key, tube
                    if name == "doublet":
                        yield "theory-doublet", key, doublet_regions(plan, g, variation)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    rows = {}
    for name, key, values in observations():
        if not np.isfinite(list(values.values())).all():
            raise ArithmeticError(key)
        rows.setdefault(name, []).append({**key, **{k: f"{v:.12g}" for k, v in values.items()}})
    for name, table in rows.items():
        with (output / f"{name}.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, table[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)


if __name__ == "__main__":
    main()
