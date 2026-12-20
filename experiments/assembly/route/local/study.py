"""Exterior approach to the PEC boundary on a fixed physical length of feedline."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np

from examples.feeder_clearance import WIRE_RADIUS

from ... import site
from ...records import cache, save
from .rule import GRIDS, SIDES, STARTS, PROBES, nodes, phase

HEIGHTS = 1e-6 * np.array([20, 10, 5, 2.5])


def check_mesh(state, grid, side, positions):
    """Verify the phase calculation directly against both orientations of the path."""
    tube = state.currents[0].surface
    assert tube.a == WIRE_RADIUS
    dz = tube.tangent[:, 2]
    vertical = (abs(dz) > 0.99999) & (abs(tube.origin[:, 1] - SIDES[side]) < 1e-12)
    z0 = tube.origin[vertical, 2]
    length = tube.length[vertical]
    mid = z0 + 0.5 * length * dz[vertical]
    for z in positions:
        (i,) = np.flatnonzero(abs(z - mid) < 0.5 * length)
        _, offset, nearest = phase(GRIDS[grid], z)
        np.testing.assert_allclose(
            [z - mid[i], 0.5 * length[i] - abs(z - mid[i])], [offset, nearest], atol=1e-13, rtol=0
        )


def sample(state, grid, side, z, phi):
    """Evaluate complex components at four radii, then extrapolate before taking norms."""
    check_mesh(state, grid, side, z)
    center = np.zeros((len(z), 3))
    center[:, 1] = SIDES[side]
    center[:, 2] = z
    radial = np.column_stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)))
    hoop = np.column_stack((-np.sin(phi), np.cos(phi), np.zeros_like(phi)))
    points = center[:, None, None, :] + (WIRE_RADIUS + HEIGHTS)[None, :, None, None] * radial
    e = state.near_field(points.reshape(-1, 3))[0].numpy().reshape(points.shape)
    e = np.stack(((e * hoop).sum(axis=3), e[..., 2]), axis=-1)
    return (e[:, :-2] - 6 * e[:, 1:-1] + 8 * e[:, 2:]) / 3


def ring(grid, side, z, phi, trace):
    """RMS over azimuth. The first cosine has unit RMS normalization."""

    def rms(x):
        return float(np.sqrt((abs(x) ** 2).mean()))

    previous, current = trace
    first = np.sqrt(2) * np.mean(current[:, 0] * np.cos(phi))
    return dict(
        grid=grid,
        leg=side,
        z_m=z,
        angles=len(phi),
        hoop_Vm=rms(current[:, 0]),
        axial_Vm=rms(current[:, 1]),
        hoop_step_Vm=rms(current[:, 0] - previous[:, 0]),
        axial_step_Vm=rms(current[:, 1] - previous[:, 1]),
        cos_re_Vm=first.real,
        cos_im_Vm=first.imag,
    )


def measure(state, grid, side, start):
    rule = list(nodes(start))
    positions = [z for z, *_ in rule]
    phi = np.arange(6) * np.pi / 3
    main = sample(state, grid, side, positions, phi)
    for z, trace in zip(positions, main, strict=True):
        yield ring(grid, side, z, phi, trace)

    # Refine the azimuthal rule on exactly the coarse axial nodes.
    indices = [i for i, (_, w, _, _) in enumerate(rule) if w]
    refined = [positions[i] for i in indices]
    offset = phi + np.pi / 6
    added = sample(state, grid, side, refined, offset)
    for i, trace in zip(indices, added, strict=True):
        yield ring(
            grid, side, positions[i], np.r_[phi, offset], np.concatenate((main[i], trace), axis=1)
        )


def probes(state, grid, positions=PROBES):
    """Repeat the positive-leg probes with their complex angular projection."""
    phi = np.arange(12) * np.pi / 6
    for z, trace in zip(positions, sample(state, grid, "plus", positions, phi), strict=True):
        yield ring(grid, "plus", z, phi, trace)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    p.add_argument("--cache", type=Path)
    args = p.parse_args()
    rows = []
    with cache(args.cache):
        for grid in GRIDS:
            state = site.prepare(site.GRIDS[grid], "pec", loaded=True).solve()
            rows.extend(probes(state, grid))
            for start in STARTS:
                for side in SIDES:
                    rows.extend(measure(state, grid, side, start))
                    save(args.path, rows)
            del state


if __name__ == "__main__":
    main()
