"""Focused dielectric checks. Run as a module with one BLAS thread."""

import argparse
import csv
from pathlib import Path

import numpy as np

from .hertz import incident, reaction, series
from .sensitivity import automatic, directional, recipe, reciprocal
from .sphere import efficiencies, fractions, mixture
from .vie import Cube, _dyads
from .wave import far, fluxes, plane, powers, probe

K = 6.283185308 * 299.792458 / 299.8
SIDE = 0.08
LOSSY = 1 - 0.2j  # susceptibility, epsilon_r = 2 - 0.2j


def write(folder, name, headers, rows):
    path = folder / f"{name}.csv"
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(headers.split())
        for row in rows:
            writer.writerow([f"{x:.12g}" if isinstance(x, float) else x for x in row])
    print(path, flush=True)


def components(values):
    return [part for value in values for part in (value.real, value.imag)]


def relative(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


def kernel(folder):
    d = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 1], [1, 1, 1], [0, 0, 2], [0, 1, 2]])
    rows = []
    for q in [0, K * SIDE / 4, 1.3]:
        ref = _dyads(d, q, 18)
        for p in [4, 6, 8, 10]:
            error = np.max(abs(_dyads(d, q, p) - ref), axis=(1, 2))
            rows.append((q, p, *error))
    write(folder, "kernel", "kh order self face edge vertex gap oblique", rows)

    rows = []
    # Helsing and Perfekt, Table 1, alpha+(1). Unit-volume normalized limit.
    ref = -1.638415712936517
    for n in [1, 2, 4, 8, 16]:
        c = Cube(n, SIDE, 0)
        inc = plane(c)
        _, e0 = c.solve(inc, -1, rtol=2e-9)
        _, e2 = c.solve(inc, 1)
        alpha = -e0[:, 0].mean().real
        rows.append((n, alpha, alpha / ref - 1, e2[:, 0].mean().real))
    write(folder, "static", "n alpha_eps0 relative_error_eps0 alpha_eps2", rows)


def controls(folder):
    c = Cube(4, SIDE, K)
    inc = plane(c)
    g = c.green()
    eye = np.eye(len(g))
    rows = []
    for kind, op in [
        ("full", g),
        ("omit_local", g + eye / 3),
        ("real_kernel", g.real),
        ("real_self", g - 1j * np.diag(g.imag.diagonal())),
    ]:
        e = np.linalg.solve(eye - op * LOSSY, inc.ravel()).reshape(-1, 3)
        m = (1j * c.k * c.dv / c.eta) * LOSSY * e
        ext, loss, scat = powers(c, LOSSY, inc, (m, e))
        rows.append((kind, ext, loss, scat, (ext - loss - scat) / ext))
    write(folder, "controls", "kernel extinction_W absorption_W scattering_W balance", rows)

    m, e = c.solve(inc, LOSSY)
    _, loss, scat = powers(c, LOSSY, inc, (m, e))
    rows = []
    for r in [0.1, 0.16]:
        for angular, cell in [(6, 2), (10, 2), (10, 3), (14, 3), (14, 4)]:
            s, a = fluxes(c, m, r, angular, cell)
            rows.append((r, angular, cell, s, a, s / scat - 1, a / loss - 1))
    write(folder, "flux", "radius_m angular cell outward_scat_W inward_total_W scat_rel loss_rel", rows)


def cubes(folder):
    wave, near, slopes = [], [], []
    for n in [1, 2, 4, 8, 16, 24, 32]:
        c = Cube(n, SIDE, K)
        inc = plane(c)
        for chi in [1, LOSSY]:
            m, e = c.solve(inc, chi)
            ext, loss, scat = powers(c, chi, inc, (m, e))
            f = far(c, m, [[0, 0, 1], [0, 0, -1]])[:, 0]
            wave.append((n, -chi.imag, scat, loss, (ext - loss - scat) / ext, *components(f)))
        if n >= 4:
            for point in [[0.074, 0, 0], [0.041, 0, 0], [0.041, 0.039, 0.039]]:
                a, b = probe(c, m, point, 3)
                e4, h4 = probe(c, m, point, 4)
                near.append((n, *point, *components(e4), relative(a, e4), relative(b, h4)))
        if n in (4, 8, 16):
            u, du, fd = directional(c)
            slopes.append((n, 2 * n**3, u, du, fd, fd / du - 1))
    write(folder, "cube", "n loss_factor scat_W abs_W balance fwd_r_V fwd_i_V back_r_V back_i_V", wave)
    write(
        folder, "proximity", "n x_m y_m z_m Exr Exi Eyr Eyi Ezr Ezi E_quad_rel H_quad_rel", near
    )
    write(folder, "gradient", "n parameters U_W_sr dU_dt centered_fd relative_error", slopes)


def spheres(folder):
    x = 1.3
    a = SIDE / 2
    rows = []
    for n in [4, 8, 16, 24, 32]:
        c = Cube(n, SIDE, x / a)
        inc = plane(c)
        phi = fractions(c, 10)
        center = fractions(c)
        for eps in [2 - 0.2j, 5 - 0.05j]:
            ref = efficiencies(x, eps)
            for kind, fill, chi in [
                ("center", center, center * (eps - 1)),
                ("scalar", phi, phi * (eps - 1)),
                ("tensor", phi, mixture(c, eps, phi)),
            ]:
                if n == 32 and kind != "tensor":
                    continue
                response = c.solve(inc, chi)
                q = np.array(powers(c, chi, inc, response)) * (2 * c.eta / (np.pi * a**2))
                balance = (q[0] - q[1] - q[2]) / q[0]
                rows.append((
                    n, eps.real, -eps.imag, kind, fill.mean() * 6 / np.pi - 1,
                    q[1], q[2], ref[1], ref[2], q[1] / ref[1] - 1, q[2] / ref[2] - 1, balance,
                ))
    write(
        folder, "sphere",
        "n eps loss model volume_rel Qabs Qscat Mie_abs Mie_scat error_abs error_scat balance", rows,
    )


def dipoles(folder):
    a, eps = SIDE / 2, 1 + LOSSY
    rows = []
    for n in [4, 8, 16, 24, 32]:
        c = Cube(n, SIDE, K)
        phi = fractions(c, 10)
        chi = mixture(c, eps, phi)
        slope = mixture(c, eps, phi, derivative=True)
        for gap in [0.034, 0.01]:
            inc = incident(c, gap, 4)
            g, dg = reaction(c, chi, slope, inc)
            ref = series(K, a, gap, eps)
            terms = abs(series(K, a, gap, eps, 62) / ref - 1)
            step = 1e-4
            gp, gm = [series(K, a, gap, eps + d) for d in (step, -step)]
            dref = (gp - gm) / (2 * step)
            for j, pol in enumerate(("axial", "transverse")):
                rows.append((
                    n, gap, pol, *components((g[j], ref[j])), abs(g[j] / ref[j] - 1),
                    *components((dg[j], dref[j])), abs(dg[j] / dref[j] - 1), terms[j],
                ))
    write(
        folder, "dipole",
        "n gap_m pol G_r G_i Mie_r Mie_i G_error dG_r dG_i dMie_r dMie_i dG_error series_change", rows,
    )


def autograd(folder):
    # Import Torch only after the largest FFTs and Krylov spaces have retired.
    c = Cube(4, SIDE, K)
    chi, _ = recipe(c)
    rows = []
    for kind in ["graded", "vacuum_cells"]:
        if kind == "vacuum_cells":
            chi[::5] = 0
        a, b = reciprocal(c, chi), automatic(c, chi)
        rows.append((kind, *(np.max(abs(x - y)) / np.max(abs(y)) for x, y in zip(a, b))))
    write(folder, "autograd", "model objective_rel eps_max_rel loss_max_rel", rows)


if __name__ == "__main__":
    experiments = (kernel, controls, cubes, spheres, dipoles, autograd)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--only", choices=[f.__name__ for f in experiments])
    args = parser.parse_args()
    folder = args.output
    folder.mkdir(exist_ok=True, parents=True)
    for experiment in experiments:
        if args.only is None or experiment.__name__ == args.only:
            experiment(folder)
