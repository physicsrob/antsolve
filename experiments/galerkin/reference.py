"""Independent spectral solution of the fixed open-tube dipole in reference.md.

Only regeneration needs SciPy. Run with one BLAS thread and redirect stdout
to a CSV. No NEC or other wire-solver code participates in this calculation.
"""

import csv
import sys

import numpy as np
from scipy import fft, special

HALF_LENGTH_M = 0.25
RHO = 0.001 / HALF_LENGTH_M
DRIVE_FRACTION = 1 / 21
ETA = 376.73
FREQUENCIES_HZ = (275000000, 285000000, 299792458, 525000000, 550000000, 575000000, 600000000)
LEVELS = (8, 16, 32, 64, 128, 256, 512, 1024)
CUTOFF = 16384
PANEL_ORDER = 16
BRANCH_ORDER = 48


def electrical_length(frequency_hz):
    """Dimensionless k times half-length, using the listing's wave speed."""
    return 6.283185308 * HALF_LENGTH_M * frequency_hz / 299.8e6


def orders(modes):
    return np.arange(1, 2 * modes, 2)


def excitation(modes, *, fraction=DRIVE_FRACTION):
    """Exact averages of cos(n asin(x)) over the central driven interval."""
    n = orders(modes)
    d = fraction
    t = np.arcsin(d)
    return t / (2 * d) * (np.sinc((n - 1) * t / np.pi) + np.sinc((n + 1) * t / np.pi))


def odd_bessels(modes, q):
    """J_1 through J_(2*modes-1) on an increasing positive wavenumber grid."""
    result = np.zeros((modes, len(q)))
    prev, curr = special.j0(q), special.j1(q)
    result[0] = curr
    for n in range(2, 2 * modes):
        # Upward recurrence only in its stable, oscillatory region q >= n.
        i = q.searchsorted(n)
        prev[i:] = (2 * (n - 1) / q[i:]) * curr[i:] - prev[i:]
        prev, curr = curr, prev
        if n % 2 == 1:
            result[n // 2, i:] = curr[i:]
            # Evaluate the transition directly. Below it the discarded part
            # is exponentially small. Check against direct J_n in the tests.
            start = q.searchsorted(n - 22 * np.cbrt(n))
            result[n // 2, start:i] = special.jv(n, q[start:i])
    return result


def _evanescent(kappa, q, rho=RHO):
    x = rho * np.sqrt(q**2 - kappa**2)
    return special.i0e(x) * special.k0e(x) / (2 * np.pi)


def _remainder(kappa, q, green, rho=RHO):
    # The subtracted large-q term is integrated to infinity in operator().
    return (kappa**2 / q**2 - 1) * green + 1 / (4 * np.pi * rho * q)


def branch_integral(kappa, modes, order, *, rho=RHO):
    """Integrate from 0 to 8, splitting at the propagating spectrum edge."""
    node, weight = special.roots_legendre(order)
    u = (1 + node) / 2
    lower = kappa * (1 - u**4)
    upper = kappa + (8 - kappa) * u**4
    q = np.concatenate((lower, upper))
    w = 2 * weight * u**3
    w = np.concatenate((kappa * w, (8 - kappa) * w))
    x = rho * np.sqrt(kappa**2 - lower**2)
    propagating = -0.25j * special.j0(x) * special.hankel2(0, x)
    green = np.concatenate((propagating, _evanescent(kappa, upper, rho)))
    bessel = special.jv(orders(modes)[:, None], q)
    return (bessel * (w * _remainder(kappa, q, green, rho))) @ bessel.T


def high_integral(kappa, modes, cutoff, order, *, rho=RHO):
    """Integrate the evanescent remainder on panels of width 8, in blocks."""
    if cutoff < 8 or cutoff % 8 != 0:
        raise ValueError("cutoff must be a positive multiple of 8")
    node, weight = special.roots_legendre(order)
    integral = np.zeros((modes, modes))
    for start in range(8, cutoff, 2048):
        mid = np.arange(start + 4, min(start + 2048, cutoff), 8)
        q = (mid[:, None] + 4 * node).ravel()
        w = np.tile(4 * weight, len(mid))
        bessel = odd_bessels(modes, q)
        r = _remainder(kappa, q, _evanescent(kappa, q, rho), rho)
        integral += (bessel * (w * r)) @ bessel.T
    return integral


def operator(kappa, high, branch_order, *, rho=RHO):
    """Complex symmetric Galerkin impedance in the global open-rim basis."""
    modes = len(high)
    n = orders(modes)
    matrix = branch_integral(kappa, modes, branch_order, rho=rho) + high
    # For positive odd n,m the integral of J_n(q) J_m(q) / q is delta_nm/(2n).
    matrix[np.diag_indices(modes)] -= 1 / (8 * np.pi * rho * n)
    return 1j * ETA * np.pi / kappa * n[:, None] * n * matrix


def currents(matrix):
    """Solve the usual problem and a control with the leading rim term removed."""
    modes = len(matrix)
    rim = (-1) ** np.arange(modes) * orders(modes)
    c, correction = np.linalg.solve(matrix, np.column_stack((excitation(modes), rim))).T
    # Eliminate the Lagrange multiplier imposing rim.T @ c = 0.
    constrained = c - correction * ((rim @ c) / (rim @ correction))
    return c, constrained


def radiation(kappa, c, angular_order=32):
    """Compute complex r E_theta and power by direct spatial integration.

    The axial integral uses a midpoint sine transform of the physical current.
    The ring integral samples the azimuthal phase directly. This path uses
    neither the spectral Green function nor the Bessel transform of the basis.
    """
    angles, weights = special.roots_legendre(angular_order)
    u = np.concatenate(([0.0, np.sqrt(0.5)], angles))
    sine = np.sqrt(1 - u**2)
    points = 2 * len(c) + 32
    v = (np.arange(points) + 0.5) * (np.pi / points)
    coeff = np.zeros(points, complex)
    coeff[: 2 * len(c) : 2] = (-1) ** np.arange(len(c)) * c / 2
    current = fft.dst(coeff, type=3)
    axial = np.cos(kappa * np.outer(u, np.cos(v))) @ (current * np.sin(v)) * (np.pi / points)
    phi = np.arange(16) * (2 * np.pi / 16)
    ring = np.cos(kappa * RHO * np.outer(sine, np.cos(phi))).mean(axis=1)
    field = 1j * ETA * kappa / (4 * np.pi) * sine * ring * axial
    power = np.pi / ETA * (weights @ abs(field[2:]) ** 2)
    return field[0], field[1], power


def row(frequency_hz, study, c, cutoff, panel_order, branch_order):
    admittance = excitation(len(c)) @ c
    z = 1 / admittance
    accepted = admittance.real / 2
    e90, e45, radiated = radiation(electrical_length(frequency_hz), c)
    gain = 2 * np.pi * abs(e90) ** 2 / (ETA * accepted)
    return dict(
        frequency_hz=frequency_hz,
        study=study,
        modes=len(c),
        unknowns=len(c) - int(study == "rim"),
        cutoff=cutoff,
        panel_order=panel_order,
        branch_order=branch_order,
        r_ohm=z.real,
        x_ohm=z.imag,
        e90_real_v=e90.real,
        e90_imag_v=e90.imag,
        e45_real_v=e45.real,
        e45_imag_v=e45.imag,
        accepted_w=accepted,
        radiated_w=radiated,
        gain90_dbi=10 * np.log10(gain),
    )


def study(frequency_hz):
    kappa = electrical_length(frequency_hz)
    high = high_integral(kappa, LEVELS[-1], CUTOFF, PANEL_ORDER)
    matrix = operator(kappa, high, BRANCH_ORDER)
    for modes in LEVELS:
        c, taper = currents(matrix[:modes, :modes])
        label = "reference" if modes == LEVELS[-1] else "basis"
        yield row(frequency_hz, label, c, CUTOFF, PANEL_ORDER, BRANCH_ORDER)
        yield row(frequency_hz, "rim", taper, CUTOFF, PANEL_ORDER, BRANCH_ORDER)

    # At fixed basis size, perturb one integration parameter at a time.
    for label, cutoff, panel, branch in (
        ("branch", CUTOFF, PANEL_ORDER, 32),
        ("panel", CUTOFF, 20, BRANCH_ORDER),
        ("tail", CUTOFF // 4, PANEL_ORDER, BRANCH_ORDER),
        ("tail", CUTOFF // 2, PANEL_ORDER, BRANCH_ORDER),
    ):
        other = high if label == "branch" else high_integral(kappa, LEVELS[-1], cutoff, panel)
        c, _ = currents(operator(kappa, other, branch))
        yield row(frequency_hz, label, c, cutoff, panel, branch)


def main():
    writer = None
    for frequency_hz in FREQUENCIES_HZ:
        for result in study(frequency_hz):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=result, lineterminator="\n")
                writer.writeheader()
            writer.writerow(result)


if __name__ == "__main__":
    main()
