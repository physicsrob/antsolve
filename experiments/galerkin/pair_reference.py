"""Spectral check of the two aligned open cylinders in parallel_lines.nec.

See pair_reference.md for the averaged-boundary-condition limitation. Use
the optional SciPy research environment and redirect stdout to a CSV.
"""

import csv
import sys

import numpy as np
from scipy import special

from . import reference as tube

FREQUENCY_HZ = 299792458
KAPPA = tube.electrical_length(FREQUENCY_HZ)
SEPARATION = 0.01 / tube.HALF_LENGTH_M
MUTUAL_CUTOFF = 2048
ANGULAR_ORDER = 32


def mutual_green(q, k=KAPPA, spacing=SEPARATION):
    """Axial transform of G averaged over the source and observation rings."""
    transverse = np.sqrt(abs(k**2 - q**2))
    s = tube.RHO * transverse
    h = spacing * transverse
    green = np.empty(len(q), complex)
    wave = q < k
    green[wave] = -0.25j * special.j0(s[wave]) ** 2 * special.hankel2(0, h[wave])
    # The product is small at large q even when its factors are large.
    u, v = s[~wave], h[~wave]
    green[~wave] = special.i0e(u) ** 2 * special.k0e(v) * np.exp(2 * u - v) / (2 * np.pi)
    return green


def mutual(
    modes,
    cutoff=MUTUAL_CUTOFF,
    panel=tube.PANEL_ORDER,
    branch=tube.BRANCH_ORDER,
    *,
    k=KAPPA,
    spacing=SEPARATION,
):
    """Mutual Galerkin block. The disjoint-ring spectrum decays exponentially."""
    node, weight = special.roots_legendre(branch)
    u = (1 + node) / 2
    w = 2 * weight * u**3
    low = k * (1 - u**4)
    high = k + (8 - k) * u**4
    node, weight = special.roots_legendre(panel)
    mid = np.arange(12, cutoff, 8)
    q = np.concatenate((low[::-1], high, (mid[:, None] + 4 * node).ravel()))
    w = np.concatenate((k * w[::-1], (8 - k) * w, np.tile(4 * weight, len(mid))))
    bessel = tube.odd_bessels(modes, q)
    n = tube.orders(modes)
    factor = (k**2 / q**2 - 1) * mutual_green(q, k, spacing)
    integral = (bessel * (w * factor)) @ bessel.T
    return 1j * tube.ETA * np.pi / k * n[:, None] * n * integral


def modes_at_port(own, cross):
    """Currents for unit equal and opposite drives, with rim controls."""
    common, common_rim = tube.currents(own + cross)
    differential, differential_rim = tube.currents(own - cross)
    return (common, differential), (common_rim, differential_rim)


def field_amplitudes(u, coeff, k=KAPPA):
    """Field amplitude of each x-directed tube about its own center.

    u is the observation direction's x component. The polarization points
    opposite to the transverse projection of +x.
    """
    sine = np.sqrt(1 - u**2)
    q = k * u
    n = tube.orders(len(coeff))[:, None]
    # J_(n-1) + J_(n+1) = 2 n J_n / q includes the limit at q = 0.
    transform = (np.pi / 2) * (special.jv(n - 1, q) + special.jv(n + 1, q))
    axial = transform.T @ coeff
    ring = special.j0(k * tube.RHO * sine)
    return 1j * tube.ETA * k / (4 * np.pi) * (sine * ring)[:, None] * axial


def radiation(lower, upper, order=ANGULAR_ORDER, *, k=KAPPA, spacing=SEPARATION):
    """Sum complex fields before squaring and also retain interference power."""
    cosines, w = special.roots_legendre(order)
    u = np.concatenate(([0, np.sqrt(0.5)], cosines))
    a, b = field_amplitudes(u, np.column_stack((lower, upper)), k).T
    kd = k * spacing
    e90_phi = a[0] + b[0]
    e45_theta = -(a[1] + b[1] * np.exp(1j * kd / np.sqrt(2)))

    # Sphere integration uses +x as the polar axis. The upper cylinder has
    # an additional outgoing-wave phase proportional to the z component.
    a, b = a[2:, None], b[2:, None]
    psi = np.arange(order) * (2 * np.pi / order)
    z = np.outer(np.sqrt(1 - cosines**2), np.cos(psi))
    phase = np.exp(1j * kd * z)

    def integrate(values):
        return (np.pi / tube.ETA) * (w @ values.mean(axis=1))

    return dict(
        e90_theta_real_v=0.0,
        e90_theta_imag_v=0.0,
        e90_phi_real_v=e90_phi.real,
        e90_phi_imag_v=e90_phi.imag,
        e45_theta_real_v=e45_theta.real,
        e45_theta_imag_v=e45_theta.imag,
        e45_phi_real_v=0.0,
        e45_phi_imag_v=0.0,
        radiated_w=integrate(abs(a + b * phase) ** 2),
        lower_self_w=integrate(abs(a) ** 2),
        upper_self_w=integrate(abs(b) ** 2),
        interference_w=integrate(2 * (a.conj() * b * phase).real),
        common_radiated_w=integrate(abs((a + b) * (1 + phase) / 2) ** 2),
        differential_radiated_w=integrate(abs((a - b) * (1 - phase) / 2) ** 2),
    )


def row(
    study,
    modes,
    cutoff=tube.CUTOFF,
    mutual_cutoff=MUTUAL_CUTOFF,
    panel=tube.PANEL_ORDER,
    branch=tube.BRANCH_ORDER,
    angular=ANGULAR_ORDER,
    *,
    hz=FREQUENCY_HZ,
    spacing=SEPARATION,
):
    plus, minus = modes
    lower, upper = (plus + minus) / 2, (plus - minus) / 2
    b = tube.excitation(len(lower))
    y_plus, y_minus = b @ plus, b @ minus
    y = b @ lower
    z = 1 / y
    accepted = y.real / 2
    fields = radiation(lower, upper, angular, k=tube.electrical_length(hz), spacing=spacing)
    e90 = complex(fields["e90_phi_real_v"], fields["e90_phi_imag_v"])
    gain = 2 * np.pi * abs(e90) ** 2 / (tube.ETA * accepted)
    return dict(
        frequency_hz=hz,
        study=study,
        modes=len(lower),
        unknowns=2 * (len(lower) - int(study == "rim")),
        cutoff=cutoff,
        mutual_cutoff=mutual_cutoff,
        panel_order=panel,
        branch_order=branch,
        angular_order=angular,
        r_ohm=z.real,
        x_ohm=z.imag,
        r_common_ohm=(1 / y_plus).real,
        x_common_ohm=(1 / y_plus).imag,
        r_differential_ohm=(1 / y_minus).real,
        x_differential_ohm=(1 / y_minus).imag,
        accepted_w=accepted,
        common_accepted_w=y_plus.real / 4,
        differential_accepted_w=y_minus.real / 4,
        gain90_dbi=10 * np.log10(gain),
        **fields,
    )


def study():
    n = tube.LEVELS[-1]
    high = tube.high_integral(KAPPA, n, tube.CUTOFF, tube.PANEL_ORDER)
    own = tube.operator(KAPPA, high, tube.BRANCH_ORDER)
    cross = mutual(n)
    for count in tube.LEVELS:
        regular, rim = modes_at_port(own[:count, :count], cross[:count, :count])
        yield row("reference" if count == n else "basis", regular)
        yield row("rim", rim)
    yield row("angular", regular, angular=64)

    # Isolate the two cutoffs. Only the self block has a slow spectral tail.
    for cutoff in (tube.CUTOFF // 2, tube.CUTOFF * 2):
        other = tube.high_integral(KAPPA, n, cutoff, tube.PANEL_ORDER)
        regular, _ = modes_at_port(tube.operator(KAPPA, other, tube.BRANCH_ORDER), cross)
        yield row("tail", regular, cutoff=cutoff)
    for cutoff in (MUTUAL_CUTOFF // 4, MUTUAL_CUTOFF // 2):
        regular, _ = modes_at_port(own, mutual(n, cutoff))
        yield row("mutual_tail", regular, mutual_cutoff=cutoff)
    for label, panel, branch in (
        ("branch", tube.PANEL_ORDER, 32),
        ("panel", 20, tube.BRANCH_ORDER),
    ):
        other = high if label == "branch" else tube.high_integral(KAPPA, n, tube.CUTOFF, panel)
        regular, _ = modes_at_port(
            tube.operator(KAPPA, other, branch), mutual(n, panel=panel, branch=branch)
        )
        yield row(label, regular, panel=panel, branch=branch)


def main():
    rows = list(study())
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
