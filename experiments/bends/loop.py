"""Closed torus control using elliptic integrals and no axial mesh.

Run with a single BLAS thread and redirect stdout to evidence/loop.csv.
The series and quadrature orders target only the small rings listed below.
"""

import csv
import sys

import numpy as np
from scipy import special

RADII_M = (0.002, 0.005, 0.010)
A = 0.001
FREQUENCY_HZ = 299792458
K = 6.283185308 * FREQUENCY_HZ / 299.8e6
ETA = 376.73
MODES = (0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32)
MEAN_NODES = 128
DIFFERENCE_NODES = 192
DEGREE = 14


def ring_kernel(product, separation2, degree=DEGREE):
    """Mean of cos(alpha) exp(-j k d) / d over the angle between two rings.

    'product' is the product of their radii. 'separation2' is the squared
    distance between their closest points. Use the complementary parameter
    explicitly so K remains finite for arbitrarily close quadrature points.
    """
    span2 = separation2 + 4 * product
    span = np.sqrt(span2)
    x = separation2 / span2
    # S[j] is the average of (d / span) ** (j-1), see loop.md.
    s = [
        (2 / np.pi) * special.ellipkm1(x),
        1.0,
        (2 / np.pi) * special.ellipe(1 - x),
        (1 + x) / 2,
    ]
    total = (1 + x) * s[0] - 2 * s[2]
    # The term linear in k vanishes exactly. Its integrand is proportional
    # to cos(alpha). Start the dynamic correction at second order.
    arg = -1j * K * span
    coefficient = arg
    for j in range(2, degree + 1):
        s.append((j * (1 + x) * s[j] - (j - 1) * x * s[j - 2]) / (j + 1))
        coefficient = coefficient * arg / j
        total = total + coefficient * ((1 + x) * s[j] - 2 * s[j + 2])
    return total / ((1 - x) * span)


def matrix(
    radius,
    m_max,
    *,
    mean_nodes=MEAN_NODES,
    difference_nodes=DIFFERENCE_NODES,
    degree=DEGREE,
):
    """Galerkin impedance for unscaled cos(m phi) over the cross section."""
    if radius <= A or 2 * K * (radius + A) > 0.15:
        raise ValueError("this series targets small non-self-intersecting rings")
    psi = np.arange(mean_nodes) * (2 * np.pi / mean_nodes)
    node, weight = special.roots_legendre(difference_nodes)
    u = (node + 1) / 2
    # Half the angle difference lies in [-pi/2, pi/2]. Use the positive
    # side and transpose for the negative side, clustering near the log.
    v = (np.pi / 2) * u[:, None] ** 6
    quadrature = (3 * weight * u**5 / mean_nodes)[:, None]
    phi, other = psi + v, psi - v
    product = (radius - A * np.cos(phi)) * (radius - A * np.cos(other))
    kernel = ring_kernel(product, (2 * A * np.sin(v)) ** 2, degree)
    modes = np.arange(m_max + 1)
    test, trial = np.cos(np.outer(modes, phi)), np.cos(np.outer(modes, other))
    half = (test * (quadrature * product * kernel).ravel()) @ trial.T
    return 0.5j * np.pi * ETA * K * (half + half.T)


def probe_operator(radius, m_max, *, probes=17, n_phi=160, n_alpha=96):
    """Direct EMF along each selected ring, with the induced sign reversed.

    Integrate the unexpanded Green function. At fixed cross-section angle
    the field integral around a whole ring is 2*pi*rho times its local
    tangential value. The target voltage is 1 V at every angle.
    """
    targets = np.linspace(0, np.pi, probes)[:, None]
    rho = radius - A * np.cos(targets)
    # Approach each target from both sides with a fourth-power spacing.
    node, w = special.roots_legendre(n_phi)
    u = (node + 1) / 2
    dphi = np.pi * u**4
    source = targets + np.r_[dphi, -dphi]
    gap = 2 * A * np.sin(np.tile(dphi, 2) / 2)
    wphi = np.tile(w * u**3, 2)
    rho_s = radius - A * np.cos(source)
    scale = 2 * np.sqrt(rho * rho_s)
    # Half the angle between points along the loop is ratio*sinh(t).
    # This stretches the narrow peak of 1/d at the closest approach.
    ratio = gap / scale
    tmax = np.arcsinh((np.pi / 2) / ratio)
    node, w = special.roots_legendre(n_alpha)
    t = tmax[..., None] * (node + 1) / 2
    s = ratio[..., None] * np.sinh(t)
    d = np.hypot(gap[:, None], scale[..., None] * np.sin(s))
    integrand = np.cos(2 * s) * np.exp(-1j * K * d) * np.cosh(t) / d
    kernel = (integrand @ w) * (ratio * tmax / np.pi)
    basis = np.cos(source[..., None] * np.arange(m_max + 1))
    return 1j * np.pi * ETA * K * rho * np.einsum("ij,ijm->im", wphi * rho_s * kernel, basis)


def radiation(radius, current, *, angles=24, circumference=128):
    """Broadside r exp(+jkr) E_phi and full-sphere power from the sheet."""
    x, w = special.roots_legendre(angles)
    u = np.r_[0, x][:, None]
    phi = np.arange(circumference) * (2 * np.pi / circumference)
    rho, z = radius - A * np.cos(phi), A * np.sin(phi)
    axial = current @ np.cos(np.outer(np.arange(len(current)), phi))
    radial = special.j1(K * rho * np.sqrt(1 - u**2))
    # Reflection symmetry of the cosine modes removes the odd sine term.
    field = (ETA * K / 2) * np.mean(rho * axial * radial * np.cos(K * u * z), axis=1)
    return field[0], (np.pi / ETA) * (w @ abs(field[1:]) ** 2)


def result(radius, study, impedance, probes, **controls):
    """Excite every ring with 1 V peak, and record the leading currents."""
    drive = np.zeros(len(impedance))
    drive[0] = 1.0
    c = np.linalg.solve(impedance, drive)
    z = 1 / c[0]
    field, power = radiation(radius, c)
    result = dict(
        radius_m=radius,
        frequency_hz=FREQUENCY_HZ,
        study=study,
        m_max=len(c) - 1,
        mean_nodes=controls.get("mean_nodes", MEAN_NODES),
        difference_nodes=controls.get("difference_nodes", DIFFERENCE_NODES),
        degree=controls.get("degree", DEGREE),
        r_ohm=z.real,
        x_ohm=z.imag,
    )
    for m in range(3):
        value = c[m] if m < len(c) else 0j
        result[f"i{m}_real_a"] = value.real
        result[f"i{m}_imag_a"] = value.imag
    result.update(
        inner_abs_a=abs(c.sum()),
        outer_abs_a=abs(c @ (-1) ** np.arange(len(c))),
        e90_real_v=field.real,
        e90_imag_v=field.imag,
        accepted_w=c[0].real / 2,
        radiated_w=power,
        sampled_defect_v=abs(probes[:, : len(c)] @ c - 1).max(),
    )
    return result


def study(radius):
    full = matrix(radius, MODES[-1])
    probes = probe_operator(radius, MODES[-1])
    for m in MODES:
        label = "reference" if m == MODES[-1] else "basis"
        yield result(radius, label, full[: m + 1, : m + 1], probes)
    for name, orders in (
        ("mean_nodes", (80, 96)),
        ("difference_nodes", (112, 144)),
        ("degree", (8, 10)),
    ):
        for order in orders:
            controls = {name: order}
            other = matrix(radius, MODES[-1], **controls)
            yield result(radius, name, other, probes, **controls)


def main():
    writer = None
    for radius in RADII_M:
        for row in study(radius):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)


if __name__ == "__main__":
    main()
