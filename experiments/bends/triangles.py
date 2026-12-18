"""Independent polygonal dipole, elbow and three-way junction controls."""

import argparse
import csv
import sys

import numpy as np

from . import facets, rwg


def mid_turn(mesh, currents, around):
    """One shared edge per polygon side at the 45° cross section."""
    xyz = mesh.points[mesh.triangles]
    plane = xyz[..., 0] + xyz[..., 2]
    seam = abs(plane) < 1e-12
    rows, opposite = np.nonzero((plane < -1e-12) & (seam.sum(1) == 2)[:, None])
    if len(rows) != around:
        raise ValueError("missing mid-turn edges")
    flow = currents.outgoing[rows, opposite]
    point = xyz[rows][seam[rows]].reshape(around, 2, 3).mean(axis=1)
    inward = (point[:, 0] - point[:, 2]) / np.sqrt(2) + 0.010 * (1 - np.sqrt(2))
    phi = np.arctan2(point[:, 1], inward)
    # The two sectors meeting each extreme have equal area in angle.
    inside = flow[np.cos(phi) > 0.999 * np.cos(np.pi / around)].sum()
    outside = flow[np.cos(phi) < -0.999 * np.cos(np.pi / around)].sum()
    return flow.sum(), 2 * (flow @ np.cos(phi)) / np.sinc(1 / around), abs(inside / outside)


def right_junction(mesh, currents):
    """Current entering the long and short arms across their complete trimmed rims."""
    center = mesh.points[mesh.triangles].mean(axis=1)
    p = center - np.array([0.01, 0, 0])
    axes = np.array([[1, 0, 0], [0.5, 0, np.sqrt(3) / 2], [-1, 0, 0]])
    group = np.argmax(p @ axes.T, axis=1)
    group[center[:, 0] < 0] = 2
    # Every interior edge cancels in this sum. At open rims its flux is zero.
    return tuple(-currents.outgoing[group == i].sum() for i in range(3))


def settings(name):
    for sides in (8, 12, 16):
        for level in (1, 2, 3, 4):
            yield level, sides, "plain", 12, 5, 2.0
    if name != "fan":
        yield 4, 20, "plain", 12, 5, 2.0
        yield 5, 16, "plain", 12, 5, 2.0
    for diagonal in ("flip", "checker"):
        yield 2, 8, diagonal, 12, 5, 2.0
    yield 3, 12, "checker", 12, 5, 2.0
    yield 2, 8, "plain", 8, 5, 2.0
    yield 2, 8, "plain", 20, 6, 2.5
    yield 3, 12, "plain", 16, 6, 2.5


def study(name, threads):
    factory = getattr(facets, name)
    for q, n, diagonal, order, degree, cutoff in settings(name):
        mesh = factory(q, n, flip=diagonal == "flip", checker=diagonal == "checker")
        current = rwg.solve(mesh, order=order, degree=degree, cutoff=cutoff, threads=threads)
        read, _ = rwg.observe(mesh, current, phi90=0 if name == "straight" else np.pi / 2)
        row = dict(
            case=name,
            level=q,
            sides=n,
            diagonal=diagonal,
            order=order,
            degree=degree,
            cutoff=cutoff,
            triangles=len(mesh.triangles),
            edges=current.unknowns,
            residual=current.residual,
            r_ohm=current.z.real,
            x_ohm=current.z.imag,
            **read,
        )
        if name == "fan":
            main, short, bridge = right_junction(mesh, current)
            row.update(
                main_real_a=main.real,
                main_imag_a=main.imag,
                short_real_a=short.real,
                short_imag_a=short.imag,
                bridge_real_a=bridge.real,
                bridge_imag_a=bridge.imag,
                closure_a=abs(main + short + bridge),
            )
        if name == "bend":
            mean, cosine, ratio = mid_turn(mesh, current, n)
            row.update(
                mean_real_a=mean.real,
                mean_imag_a=mean.imag,
                c1_real_a=cosine.real,
                c1_imag_a=cosine.imag,
                sector_ratio=ratio,
            )
        yield row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("shape", choices=("bend", "straight", "fan"))
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    writer = None
    for row in study(args.shape, args.threads):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=tuple(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow({k: v if isinstance(v, str) else format(v, ".14g") for k, v in row.items()})
        sys.stdout.flush()


if __name__ == "__main__":
    main()
