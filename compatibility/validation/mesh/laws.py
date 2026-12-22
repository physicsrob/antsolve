"""Independent physical identities on the five unmodified free-space meshes.

Only observation quadrature changes. All comparisons use peak complex phasors.
"""

import argparse
import csv
from math import pi
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from antsolve.kernels import Plan, fields

from ..ladder import far_power
from .fixtures import cases

# Undriven sections near the drive, bends and neighboring passive elements.
# Tag, one-based local segment. Center the transverse disk on that segment.
SECTIONS = {
    "half": ((1, 10),),
    "bend": ((1, 9), (2, 1)),
    "parallel_lines": ((1, 10), (2, 11)),
    "doublet": ((1, 1), (3, 14), (3, 1)),
    "yagi": ((1, 11), (2, 10), (3, 11)),
}


def sphere(observe, center, radius, n):
    """Outward real flux in W. Offset azimuths from the far-field samples."""
    u, weights = leggauss(n)
    z = np.repeat(u, 2 * n)
    phi = np.tile((np.arange(2 * n) + 0.5) * pi / n, n)
    xy = np.sqrt(1 - z * z)
    normal = np.column_stack((xy * np.cos(phi), xy * np.sin(phi), z))
    e, h = observe(center + radius * normal)
    radial = (np.cross(e, h.conj()).real * normal).sum(1) / 2
    return radius**2 * pi / n * (np.repeat(weights, 2 * n) @ radial)


def cube(observe, center, side, n, k, eta):
    """Stokes circulations and independent surface integrals on six air faces."""
    q, w = leggauss(n)
    q *= side / 2
    w *= side / 2
    # On each face, e_u cross e_v points along the positive normal axis.
    # Use the same orientation for the positive and negative face then
    # multiply by the outward sign for closed-surface flux.
    x = np.repeat(q, n)
    y = np.tile(q, n)
    half = np.full(n, side / 2)
    offsets = np.column_stack((np.r_[x, q, half, q, -half], np.r_[y, -half, q, half, q]))
    axes = np.eye(3)
    blocks = []
    for axis in range(3):
        uv = axes[[(axis + 1) % 3, (axis + 2) % 3]]
        for sign in (-1, 1):
            blocks.append(center + sign * side / 2 * axes[axis] + offsets @ uv)
    e, h = (v.reshape(3, 2, -1, 3) for v in observe(np.vstack(blocks)))

    def integrals(field):
        flux = []
        loop = []
        for axis in range(3):
            u, v = (axis + 1) % 3, (axis + 2) % 3
            flux.append(field[axis, :, : n * n, axis] @ np.outer(w, w).ravel())
            bottom, right, top, left = np.split(field[axis, :, n * n :], 4, axis=1)
            loop.append(((bottom - top)[:, :, u] + (right - left)[:, :, v]) @ w)
        return np.array(flux), np.array(loop)

    fe, ce = integrals(e)
    fh, ch = integrals(h)
    magnetic = 1j * k * eta * fh
    electric = 1j * k / eta * fe
    power, _ = integrals(0.5 * np.cross(e, h.conj()))
    outward = np.array([-1, 1])
    net = (power @ outward).sum()

    # The imaginary part of the flux need not vanish in lossless air.
    # Sample the volume separately for the two terms of the complex power theorem.
    xyz = np.stack(np.meshgrid(q, q, q, indexing="ij"), axis=-1).reshape(-1, 3)
    volume = np.einsum("i,j,k->ijk", w, w, w).ravel()
    ev, hv = observe(center + xyz)
    qe = k / (2 * eta) * (volume @ (abs(ev) ** 2).sum(1))
    qh = k * eta / 2 * (volume @ (abs(hv) ** 2).sum(1))
    return dict(
        faraday_V=np.linalg.norm(ce + magnetic),
        emf_V=np.linalg.norm(magnetic),
        ampere_A=np.linalg.norm(ch - electric),
        displacement_A=np.linalg.norm(electric),
        gauss_E_Vm=abs((fe @ outward).sum()),
        gauss_H_Am=abs((fh @ outward).sum()),
        net_W=net.real,
        abs_faces_W=abs(power.real).sum(),
        reactive_flux_var=net.imag,
        electric_var=qe,
        magnetic_var=qh,
        reactive_residual_var=net.imag - (qe - qh),
    )


def disk(observe, center, normal, a, r, n, k, eta):
    """Current phasors in A on a PEC cut. Return circulation and displacement."""
    ref = np.eye(3)[np.argmin(abs(normal))]
    u = np.cross(normal, ref)
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    phi = (np.arange(2 * n) + 0.5) * pi / n
    radial = np.cos(phi)[:, None] * u + np.sin(phi)[:, None] * v
    tangent = np.cross(normal, radial)
    # The disk inside radius a is excluded because E vanishes inside a PEC.
    t, w = leggauss(n)
    rho = (a + r) / 2 + (r - a) / 2 * t
    inside = (rho[:, None, None] * radial).reshape(-1, 3)
    e, h = observe(center + np.vstack((r * radial, inside)))
    circulation = (pi / n) * r * (h[: 2 * n] * tangent).sum()
    area = (pi / n) * (r - a) / 2 * ((rho * w) @ (e[2 * n :] @ normal).reshape(n, 2 * n).sum(1))
    return circulation, 1j * k / eta * area


def check_regions(ends, radius, wavelength, kh, middle, local, side):
    """Do not silently use a surface through metal or across the KH cutoff."""
    reach = np.linalg.norm(ends - middle, axis=1).max() + radius
    if reach >= 0.5 * wavelength or reach + 0.6 * wavelength >= kh * wavelength:
        raise ValueError("Invalid shell clearance")
    if local[1] - side / 2 <= ends[:, 1].max() + radius:
        raise ValueError("Air cube must clear all wires along y")
    if np.linalg.norm(ends - local, axis=1).max() + np.sqrt(3) * side / 2 >= kh * wavelength:
        raise ValueError("Cube could cross KH")


def sections(name, p, g, feed):
    """Check the largest disk against every segment, in wavelengths."""
    centers = g.center.numpy()
    directions = g.direction.numpy()
    half = g.length.numpy() / 2
    radii = g.radius.numpy()
    for tag, local_index in SECTIONS[name]:
        i = np.flatnonzero(p.tags == tag)[local_index - 1]
        r = 4 * radii[i]
        if i == feed or r >= half[i]:
            raise ValueError("Disk too close to source or segment endpoint")
        delta = centers[i] - centers
        axial = np.clip((delta * directions).sum(1), -half, half)
        nearest = np.linalg.norm(delta - axial[:, None] * directions, axis=1)
        if ((nearest <= r + radii) & (np.arange(p.n) != i)).any():
            raise ValueError("Disk could touch another segment")
        if np.linalg.norm(delta, axis=1).max() + r >= p.kh:
            raise ValueError("Disk could cross KH")
        yield tag, local_index, i, radii[i] * g.wavelength.item()


def measure(name, model, records):
    if model.ground != -1 or model.loads or len(model.sources) != 1:
        raise ValueError("Expected a lossless, single-source wire antenna in free space")
    p = Plan(model)
    g = p.geometry()
    abc = p.solve(g)[-1]
    current = (abc[0] + abc[2]).numpy()
    (feed,) = p.feeds
    accepted = 0.5 * (model.sources[0][2] * current[feed].conjugate()).real
    wavelength = g.wavelength.item()
    k = p.profile.two_pi / wavelength
    eta = p.profile.eta
    ends = np.array([point for w in model.wires for point in (w.a, w.b)])
    middle = (ends.min(0) + ends.max(0)) / 2
    centers = g.center.numpy() * wavelength
    side = wavelength / 32
    local = centers[feed] + side * np.array([1, 2, 1])
    check_regions(ends, max(w.radius for w in model.wires), wavelength, p.kh, middle, local, side)
    cuts = list(sections(name, p, g, feed))

    def observe(points):
        return fields(g, abc, points, plan=p)

    for n in (12, 24):
        records["power"].append(
            dict(
                case=name,
                order=n,
                accepted_W=accepted,
                inner_W=sphere(observe, middle, 0.5 * wavelength, n),
                outer_W=sphere(observe, middle, 0.6 * wavelength, n),
                far_W=far_power(p, g, abc, n),
            )
        )

    for n in (4, 8, 16):
        records["air"].append(dict(case=name, order=n, **cube(observe, local, side, n, k, eta)))
        for tag, local_index, i, a in cuts:
            for scale in (2, 4):
                loop, disp = disk(
                    observe, centers[i], g.direction[i].numpy(), a, scale * a, n, k, eta
                )
                delta = loop - disp - current[i]
                records["cuts"].append(
                    dict(
                        case=name,
                        tag=tag,
                        segment=local_index,
                        order=n,
                        radius_m=scale * a,
                        current_re_A=current[i].real,
                        current_im_A=current[i].imag,
                        circulation_re_A=loop.real,
                        circulation_im_A=loop.imag,
                        displacement_re_A=disp.real,
                        displacement_im_A=disp.imag,
                        residual_abs_A=abs(delta),
                    )
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    rows = {name: [] for name in ("power", "air", "cuts")}
    for name, model in cases().items():
        measure(name, model, rows)
    output.mkdir(parents=True, exist_ok=True)
    for name, table in rows.items():
        with (output / f"laws-{name}.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(table[0].keys())
            for row in table:
                if not all(np.isfinite(x) for key, x in row.items() if key != "case"):
                    raise ArithmeticError(f"Nonfinite result in {row}")
                writer.writerow(
                    x if isinstance(x, (str, int)) else f"{x:.12g}" for x in row.values()
                )


if __name__ == "__main__":
    main()
