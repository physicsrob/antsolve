"""Blockwise spectral experiment on the public horizontal rod assemblies.

Equal, uniformly spaced parallel rods have repeated height sums and repeated
horizontal displacements. Build independent bare interaction blocks, then use
the actual basis (including end conditions) for the column expansion.
"""

import csv
from dataclasses import replace
from time import perf_counter

import numpy as np

from ..reference.engine import normrel
from ..reference.models import RESULTS, ROOT, reflector
from .halfspace import projected, rule
from .wire import ETA, K, Plan


def bare(field, source, eps, settings):
    # Each wire has uniform segment lengths, positions differing only in x.
    # The radius displacement is perpendicular to the plane of the image
    # line and the observer. The two signs are equivalent for dy=0.
    fi, fpos, r = field
    si, spos, half = source
    dy = abs(fpos[1] - spos[1])
    height = fpos[2] + spos[2]
    d = np.hypot(height, dy)
    y = abs(dy - r * height / d)
    z = height + r * dy / d
    dx = fi[:, None] - si[None, :]
    _, first, inv = np.unique(np.round(dx.ravel(), 12), return_index=True, return_inverse=True)
    offsets = dx.ravel()[first]
    np.testing.assert_allclose(dx, offsets[inv].reshape(dx.shape), atol=2e-12, rtol=0)
    nodes, weights = rule(settings["source_nodes"])
    s = nodes * half
    samples = projected(
        offsets[:, None] - s, z, y, 1.0, 0.0, eps, settings["order"], settings["tail"]
    )
    trig = np.stack((np.ones_like(s), np.sin(K * s), np.cos(K * s)))
    block = (samples @ (trig * weights * half).T)[inv].reshape(dx.shape + (3,)).transpose(2, 0, 1)
    return block, len(offsets)


def reflected_rods(p, g, settings, pec=False):
    if p.m.ek or p.m.loads or p.m.ground != -1 or min(g.center[:, 2]) <= 0:
        raise ValueError("Use the unloaded direct model above the interface")
    if not np.allclose(g.direction, [1, 0, 0], atol=1e-14, rtol=0):
        raise ValueError("Only +x rods")
    epsr, sigma = p.m.soil
    eps = None if pec else epsr - 1j * (ETA / K) * sigma * g.wavelength
    parts = [np.flatnonzero(p.wid == i) for i in range(len(p.m.wires))]
    xyz = g.center
    cache = {}
    points = 0
    kernels = np.empty((3, p.n, p.n), complex)
    for f in parts:
        for s in parts:
            fi, si = f[0], s[0]
            delta_y = abs(xyz[fi, 1] - xyz[si, 1])
            height = xyz[fi, 2] + xyz[si, 2]
            # Identify exact symmetries of this generator up to final
            # coordinate round-off. No production geometry tolerance implied.
            key = (
                len(f),
                len(s),
                *np.round(
                    [
                        delta_y,
                        height,
                        xyz[fi, 0] - xyz[si, 0],
                        g.length[fi],
                        g.length[si],
                        g.radius[fi],
                    ],
                    12,
                ),
            )
            if key not in cache:
                block, count = bare(
                    (xyz[f, 0], xyz[fi], g.radius[fi]),
                    (xyz[s, 0], xyz[si], g.length[si] / 2),
                    eps,
                    settings,
                )
                cache[key] = block
                points += count
            kernels[:, f[:, None], s[None, :]] = cache[key]
    ka, kb, kc = kernels
    M = sum(ka[:, idx] * a + kb[:, idx] * b + kc[:, idx] * c for idx, a, b, c in p.basis(g))
    return M, len(cache), points


def experiment():
    job = reflector(25, 41, 0.2, 2)
    with np.load(ROOT / ".build/snapshots/reflector_soil.npz") as data:
        ref = dict(data)
    p = Plan(replace(job, ground=-1), kh=None)
    field = Plan(replace(job, ground=0))
    g = p.geometry()
    basis = p.basis(g)
    start = perf_counter()
    full = p.assemble(g, basis, tile=64)
    t_direct = perf_counter() - start
    theta, phi = np.meshgrid(
        np.deg2rad(np.arange(31) * 3), np.deg2rad(np.arange(60) * 6), indexing="ij"
    )

    def evaluate(mode, x):
        a, b, c = p.currents(g, basis, x)
        current = a + c
        feed = current[p.feeds[0]]
        z = 1 / feed
        power = 0.5 * feed.real
        norm = normrel(current, ref["currents"])
        et, ep = field.field(g, (a, b, c), theta.ravel(), phi.ravel())
        et = et.reshape(theta.shape)
        ep = ep.reshape(theta.shape)
        gain = 10 * np.log10(
            np.maximum(K * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * power), 1.0e-120)
        )
        mask = ref["gain"] > ref["gain"].max() - 60
        diff = abs(gain - ref["gain"])
        level = ref["gain"] - ref["gain"].max()
        i, j = np.unravel_index(np.argmax(diff * mask), mask.shape)
        return dict(
            mode=mode,
            R=z.real,
            X=z.imag,
            port_rel=abs(z / ref["impedance"][0] - 1),
            current_rel=norm,
            field_rel=normrel(np.stack((et, ep)), np.stack((ref["etheta"], ref["ephi"]))),
            gain_max_db=diff[mask].max(),
            gain_max_10db=diff[level > -10].max(),
            gain_max_20db=diff[level > -20].max(),
            gain_max_30db=diff[level > -30].max(),
            worst_level_db=level[i, j],
            worst_theta=3 * i,
            worst_phi=6 * j,
            peak_delta_db=gain.max() - ref["gain"].max(),
        )

    placeholder = dict(
        pairs=p.n * p.n,
        unique_blocks="",
        unique_offsets="",
        direct_s="",
        image_s="",
        solve_s="",
        refine_image_rel="",
        refine_cur_rel="",
    )
    yield evaluate("frozen", ref["coeff"]) | placeholder
    last = None
    for source_nodes, order, tail in [(6, 12, 36), (12, 20, 44)]:
        options = dict(source_nodes=source_nodes, order=order, tail=tail)
        start = perf_counter()
        ground, blocks, points = reflected_rods(p, g, options)
        split = perf_counter()
        x = np.linalg.solve(full + ground, p.rhs(g))
        end = perf_counter()
        a, b, c = p.currents(g, basis, x)
        metrics = evaluate(f"integral_{order}", x)
        out = placeholder | dict(
            unique_blocks=blocks,
            unique_offsets=points,
            direct_s=t_direct,
            image_s=split - start,
            solve_s=end - split,
        )
        if last is not None:
            out.update(
                refine_image_rel=normrel(last[0], ground), refine_cur_rel=normrel(last[1], a + c)
            )
        yield metrics | out
        last = ground, a + c


if __name__ == "__main__":
    with open(RESULTS / "ground_array.csv", "w") as f:
        for i, row in enumerate(experiment()):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            print(row, flush=True)
