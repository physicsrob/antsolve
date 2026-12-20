"""Best possible transverse approximation of the true transparent-face current."""

from argparse import ArgumentParser
from csv import DictWriter
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_legendre

from ...physics.ilic.wire import point_matrix
from ...physics.peak import model, strip
from .study import configuration, drive


def sample(wire_current, cuts, order):
    """Integrate −Hy of the bare wire on x=0.01, z=0.25, per wire ampere."""
    t, w = roots_legendre(order)
    y = (cuts[:-1, None] + np.diff(cuts)[:, None] * (1 + t) / 2).ravel()
    weight = (np.diff(cuts)[:, None] * w / 2).ravel()
    # Split at the feed and cluster near the observation height.
    z_edges = np.array([-0.5, 0, 0.2, 0.24, strip.HEIGHT, 0.26, 0.3, 0.5])
    half = np.diff(z_edges)[:, None] / 2
    z = (z_edges[:-1, None] + half * (1 + t)).ravel()
    moment = (half * w).ravel() * strip.currents(wire_current, z)
    phi = np.arange(order) * (2 * np.pi / order)
    dx = 0.01 - model.WIRE.radius_m * np.cos(phi)
    rho2 = dx**2 + (y[:, None] - model.WIRE.radius_m * np.sin(phi)) ** 2
    r = np.sqrt(rho2[:, None, :] + (z - strip.HEIGHT)[:, None] ** 2)
    u = 1j * model.K * r
    curl = dx * (1 + u) * np.exp(-u) / (4 * np.pi * r**3)
    field = -(curl.mean(-1) @ moment) / strip.currents(wire_current, [strip.HEIGHT])[0]
    return y, weight, field


def project(y, weight, field, edges, p):
    """L² projection onto independent polynomials of degree p-1 on each cell."""
    best = np.empty_like(field)
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        take = (y >= a) & (y < b)
        v = legvander(2 * (y[take] - a) / (b - a) - 1, p - 1)
        c = (2 * np.arange(p) + 1) / (b - a) * (v.T @ (weight[take] * field[take]))
        best[take] = v @ c
    relative = np.sqrt((weight @ abs(field - best) ** 2) / (weight @ abs(field) ** 2))
    strip_value = 2 * weight[y < strip.HALF_WIDTH] @ best[y < strip.HALF_WIDTH]
    return relative, strip_value, best


def profile(path, y, exact, cubic, graded):
    """Show the first 100 mm of the three profiles on their shared sample grid."""

    def curve(v):
        return " ".join(
            f"{64 + 7200 * x:.2f},{308 - 14 * abs(f):.2f}"
            for x, f in zip(y, v, strict=True)
            if x < 0.1
        )

    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 820 384" '
        'font-family="sans-serif" font-size="14" fill="#172f46">',
        "<title>Current on the transparent face at z = 250 mm</title>",
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="64" y="28" font-size="16" font-weight="bold">'
        "Axial surface current per wire ampere (m⁻¹)</text>",
    ]
    for a in (0, 4, 8, 12, 16):
        y0 = 308 - 14 * a
        parts.append(
            f'<path d="M64 {y0} h720" stroke="#ced8db"/>'
            f'<text x="49" y="{y0 + 5}" text-anchor="end">{a}</text>'
        )
    for a in range(0, 101, 10):
        x = 64 + 7.2 * a
        parts.append(
            f'<path d="M{x} 308 v6" stroke="#577085"/>'
            f'<text x="{x}" y="334" text-anchor="middle">{a}</text>'
        )
    parts.extend(
        [
            '<text x="424" y="365" text-anchor="middle" font-size="16">'
            "Distance across the face from the projected wire axis (mm)</text>",
            '<path d="M319.8 106 V308" stroke="#5e7385" stroke-dasharray="4 5"/>',
            '<text x="331" y="128" fill="#5e7385">First graded cut</text>',
        ]
    )
    for a, label, values, colour, dash in (
        (64, "Bare-wire field", exact, "#142e48", "none"),
        (302, "One cubic", cubic, "#c85620", "none"),
        (516, "Four graded cubics", graded, "#069e83", "7 4"),
    ):
        pen = f'stroke="{colour}" stroke-width="3" stroke-dasharray="{dash}"'
        parts.append(
            f'<polyline points="{curve(values)}" fill="none" {pen}/>'
            f'<path d="M{a} 53 h40" {pen}/><text x="{a + 51}" y="58">{label}</text>'
        )
    path.write_text("\n".join([*parts, "</svg>", ""]))


def measurements(plot=None):
    wire = np.linalg.solve(point_matrix(model.WIRE, 6, 32768), drive(model.WIRE))
    grids = {}
    for case in ("uniform", "uniform-y", "local-y", "local-y4", "graded", "fine"):
        p, _ = configuration(case)
        grids[case] = p.axes[1], p.p
    for p in (8, 16):
        grids[f"single-{p}"] = grids["uniform"][0], p
    cuts = np.unique(
        np.concatenate(
            [[0.0, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.5], *(x for x, p in grids.values())]
        )
    )
    # Merge roundoff duplicates at the far edge of the cube.
    cuts = cuts[np.r_[np.diff(cuts) > 1e-13, True]]
    first = sample(wire, cuts, 14)
    second = sample(wire, cuts, 22)
    y, w, field = second
    exact = 2 * w[y < strip.HALF_WIDTH] @ field[y < strip.HALF_WIDTH]
    if abs(exact - strip.actual(wire, 22)) > 1e-8:
        raise ValueError("direct strip field disagrees with the separate calculation")
    profiles = {}
    for case, (edges, p) in grids.items():
        low, _, _ = project(*first, edges, p)
        value, estimate, profiles[case] = project(*second, edges, p)
        yield dict(
            case=case,
            p=p,
            intervals=len(edges) - 1,
            first_y_mm=1000 * edges[1],
            error=value,
            order_change=abs(value - low),
            best_real=estimate.real,
            best_imag=estimate.imag,
            exact_real=exact.real,
            exact_imag=exact.imag,
        )
    if plot:
        profile(plot, y, field, profiles["uniform"], profiles["local-y4"])


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--plot", type=Path)
    values = list(measurements(cli.parse_args().plot))
    out = DictWriter(sys.stdout, list(values[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(values)
