"""Separate ground-model disagreement from quadrature and cutoff effects."""

import csv
from dataclasses import replace
from time import perf_counter

import numpy as np
import PyNEC

from ..reference.engine import normrel, prepare
from ..reference.models import RESULTS, F, corpus, sloped
from .halfspace import solve
from .wire import C0, ETA, K, Plan


def ref(m, ground, kh):
    c = prepare(PyNEC, replace(m, ground=ground))
    c.kh_card(kh)
    c.xq_card(0)
    return c.get_input_parameters(0).get_impedance()[0], c.get_structure_currents(0).get_current()


def pec_exact(m):
    plan = Plan(replace(m, ground=1), kh=None)
    g = plan.geometry()
    a, b, c = plan.interactions(g, slice(None), order=16, image=True)
    return sum(a[:, j] * aa + b[:, j] * bb + c[:, j] * cc for j, aa, bb, cc in plan.basis(g))


TIGHT = dict(order=32, source_nodes=20, tail=55)


def rows():
    for angle in (0, 45, 90):
        for clearance in (0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0):
            h = clearance + 0.25 * np.sin(np.deg2rad(angle))
            m = sloped(angle, h, -1)
            fast, _ = ref(m, 0, 1.0)
            legacy, reference_current = ref(m, 2, 1.0)
            nocut, _ = ref(m, 2, 999.0)
            t = perf_counter()
            base, _, base_image = solve(m)
            cost = perf_counter() - t
            high, cur, image = solve(m, **TIGHT)
            _, _, pec = solve(m, pec=True, **TIGHT)
            yield dict(
                angle=angle,
                clearance_m=clearance,
                gn0_R=fast.real,
                gn0_X=fast.imag,
                gn2_R=legacy.real,
                gn2_X=legacy.imag,
                integral_R=high.real,
                integral_X=high.imag,
                simple_rel=abs(fast / high - 1),
                gn2_rel=abs(legacy / high - 1),
                gn2_ohm=abs(legacy - high),
                gn2_current_rel=normrel(cur, reference_current),
                gn2_nocut_rel=abs(nocut / high - 1),
                kh_delta_ohm=abs(nocut - legacy),
                refine_rel=abs(high / base - 1),
                refine_image_rel=normrel(image, base_image),
                pec_image_rel=normrel(pec, pec_exact(m)),
                seconds=cost,
            )


def fixtures():
    # Keep source maps identical and compare fields two ways, first with
    # archived reference coefficients, then using the spectral solution.
    for name, job in corpus():
        if job.ground != 2 or len(job.wires) != 1:
            continue
        m = replace(job, ground=-1)
        plan = Plan(m, kh=None)
        g = plan.geometry()
        basis = plan.basis(g)
        with np.load(RESULTS / (name + ".npz")) as data:
            ref = dict(data)
        port, current, image = solve(m, **TIGHT)
        full = plan.assemble(g, basis) + image
        coeff = np.linalg.solve(full, plan.rhs(g))
        field_plan = Plan(replace(job, ground=0))
        nt, nphi = ref["gain"].shape
        theta, phi = np.meshgrid(
            np.deg2rad(3 * np.arange(nt)), np.deg2rad(6 * np.arange(nphi)), indexing="ij"
        )
        for mode, unknown in (("frozen", ref["coeff"]), ("integral", coeff)):
            abc = plan.currents(g, basis, unknown)
            et, ep = field_plan.field(g, abc, theta.ravel(), phi.ravel())
            et, ep = et.reshape(theta.shape), ep.reshape(theta.shape)
            centers = abc[0] + abc[2]
            zin = 1 / centers[plan.feeds[0]]
            if mode == "integral":
                np.testing.assert_allclose(zin, port)
                np.testing.assert_allclose(centers, current)
            power = centers[plan.feeds[0]].real / 2
            gain = 10 * np.log10(
                np.maximum(1e-120, K * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * power))
            )
            mask = ref["gain"] > ref["gain"].max() - 60
            yield dict(
                name=name,
                mode=mode,
                R=zin.real,
                X=zin.imag,
                port_rel=abs(zin / ref["impedance"][0] - 1),
                current_rel=normrel(centers, ref["currents"]),
                field_rel=normrel(np.stack((et, ep)), np.stack((ref["etheta"], ref["ephi"]))),
                peak_delta_db=gain.max() - ref["gain"].max(),
                gain_max_db=abs(gain[mask] - ref["gain"][mask]).max(),
            )


def crossing():
    wave = C0 / (F * 1e6)
    boundary = wave * np.sqrt(0.95) / 2
    for offset in (-0.01, 0, 0.01):
        for delta in (1e-5, 1e-6, 1e-7, 1e-8):

            def values(h):
                m = sloped(0, h, -1)
                z = solve(m)[0]
                return ref(m, 2, 1.0)[0], ref(m, 2, 999.0)[0], z

            lo = values(boundary + offset - delta)
            hi = values(boundary + offset + delta)
            for method, a, b in zip(("gn2", "gn2_no_kh", "spectral"), lo, hi, strict=True):
                yield dict(
                    method=method,
                    center_m=boundary + offset,
                    offset_m=offset,
                    step_m=delta,
                    R_below=a.real,
                    R_above=b.real,
                    X_below=a.imag,
                    X_above=b.imag,
                    change_ohm=abs(b - a),
                    dR_dh=(b - a).real / (2 * delta),
                    dX_dh=(b - a).imag / (2 * delta),
                )


if __name__ == "__main__":
    for name, gen in (
        ("spectral", rows),
        ("ground_boundary", crossing),
        ("ground_fields", fixtures),
    ):
        with (RESULTS / (name + ".csv")).open("w") as out:
            for i, row in enumerate(gen()):
                if not i:
                    w = csv.DictWriter(out, row.keys())
                    w.writeheader()
                w.writerow(row)
                out.flush()
                print(name, i, flush=True)
