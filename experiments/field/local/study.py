"""Repeat the 50 mm support study at fixed drive, with a new surface observation rule."""

from argparse import ArgumentParser
from dataclasses import replace
from math import pi
from pathlib import Path

import numpy as np

from experiments.assembly import site
from experiments.assembly.records import save
from experiments.assembly.route.local.rule import GRIDS, STARTS, SIDES, nodes

from .integrate import indicators, measure, missing_orders, profile, span
from .sampling import observations
from .trace import Trace, basis, cylinder, tangent

CASES = {label: site.GRIDS[label] for label in (*GRIDS, "wire_angular")}
CASES["mean"] = replace(CASES["wire_axial"], wire_m=0)


def solve(label):
    return site.prepare(CASES[label], "pec", loaded=True).solve()


def _old_stations(trace, start):
    """Reuse the old 60 stations at the analytic surface limit."""
    z, _, _, weight = zip(*nodes(start), strict=True)
    value = trace.evaluate(z, np.arange(6) * pi / 3)
    return np.asarray(weight) @ (abs(value) ** 2).mean(axis=1)


def panel_rows(trace, start, name, options):
    """Store mean squares, so aggregation by area remains explicit."""
    indices = span(trace.leg, start)
    axial, hoop, core, error = measure(trace, indices, **options)
    jumps, slopes = indicators(trace.leg, indices)
    guard = name in ("subtract", "angular_control", "lower_end")
    if guard:
        center = missing_orders(trace, indices)
        pair = missing_orders(trace, indices, samples=2)
    for i, p in enumerate(indices):
        yield dict(
            method=name,
            panel=i,
            lo_m=trace.leg.cuts[p],
            length_m=trace.leg.lengths[p],
            axial2=axial[i],
            hoop2=hoop[i],
            core2="" if core is None else core[i],
            jump_mean2=jumps[i, 0],
            jump_first2=jumps[i, 1],
            jump_second2=jumps[i, 2],
            slope2=slopes[i],
            hoop_error2=error[i],
            missing_axial2=center[i, 0] if guard else "",
            missing_hoop2=center[i, 1] if guard else "",
            pair_axial2=pair[i, 0] if guard else "",
            pair_hoop2=pair[i, 1] if guard else "",
        )


def survey(state, label, folder):
    """Check complete panels on both legs and test lower angular orders on one leg."""
    rows = []
    path = folder / f"{label}.csv"
    for side in ("plus", "minus"):
        if side == "minus" and label not in GRIDS:
            continue
        trace = Trace(state.currents, state.k, SIDES[side])
        for start in STARTS:
            # Equal-weight average of the two six-angle mean squares is
            # the twelve-angle measurement. The graded check uses phase 0.
            methods = dict(
                subtract=dict(n=12),
                shifted=dict(n=12, phase=pi / 6),
                graded=dict(n=64, subtract=False),
            )
            if label == "wire_axial" and side == "plus" and start == 13.04:
                methods.update(
                    coarse=dict(n=8),
                    fine=dict(n=16),
                    graded48=dict(n=48, subtract=False),
                    graded80=dict(n=80, subtract=False),
                )
            if label == "wire_finer" and side == "plus" and start == 13.04:
                methods.update(
                    fine=dict(n=16),
                    modal=dict(n=12, order=76, terms=32),
                    remote=dict(n=12, remote_order=16),
                )
            if label not in GRIDS:
                methods = dict(angular_control=dict(n=12, angles=12))
            common = dict(
                leg=side,
                start_m=start,
                Z_re=state.impedance.item().real,
                Z_im=state.impedance.item().imag,
            )
            for name, options in methods.items():
                rows.extend({**common, **row} for row in panel_rows(trace, start, name, options))
                save(path, rows)
            if label in GRIDS:
                ez2, ep2 = _old_stations(trace, start)
                rows.append(dict(**common, method="stations", axial2=ez2, hoop2=ep2))
                save(path, rows)
            print(label, side, start, "finished", flush=True)


def lower_end(state, label, folder):
    """Use the frozen predictions on an additional +y span crossing the support tip."""
    trace = Trace(state.currents, state.k, SIDES["plus"])
    rows = list(panel_rows(trace, 1.70, "lower_end", dict(n=12, angles=12)))
    rows.extend(panel_rows(trace, 1.70, "graded", dict(n=64, angles=12, subtract=False)))
    save(folder / f"end-{label}.csv", rows)


def probes(state, folder):
    """A finite-height approach to the interior cut at z=13.88 m, and its two sides."""
    y = SIDES["plus"]
    trace = Trace(state.currents, state.k, y)
    leg = trace.leg
    index = int(np.argmin(abs(leg.cuts - 13.88)))
    cut = leg.cuts[index]
    np.testing.assert_allclose(cut, 13.88, rtol=0, atol=1e-13)
    phi = np.arange(6) * pi / 3
    amplitude = basis(phi, leg.m) @ leg.log_amplitudes[index]
    finite = trace.evaluate([cut], phi, finite_part=True)[0]
    rows = []
    for h in (0.0, 1e-4, 1e-5, 5e-6, 2.5e-6, 1e-6, 1e-7, 1e-8):
        x = (
            np.array([-0.005, 0.0])
            if h
            else np.r_[-0.005, -(10.0 ** np.arange(-4, -9, -1)), 10.0 ** np.arange(-4, -9, -1)]
        )
        z = cut + x
        value = trace.evaluate(z, phi, h=h, order=76, terms=32)
        if h:
            points = cylinder(z, y, leg.a + h, phi)
            native = tangent(state.near_field(points)[0].numpy(), phi)
        for i, zz in enumerate(z):
            for j in range(len(phi)):
                row = dict(x_m=zz - cut, h_m=h, angle=j)

                def include(name, c):
                    row[name + "_re"] = c.real if c is not None else ""
                    row[name + "_im"] = c.imag if c is not None else ""

                include("A", amplitude[j])
                include("B", finite[j, 0])
                include("hoop_limit", finite[j, 1])
                for component, key in enumerate(("axial", "hoop")):
                    include(key, value[i, j, component])
                    include(key + "_air", native[i, j, component] if h else None)
                rows.append(row)
    save(folder / "seam.csv", rows)


def profiles(folder):
    save(
        folder / "profile.csv",
        [
            dict(order=q, mean=val[0], first=val[1], second=val[2])
            for q in (64, 128, 256)
            for val in [profile(q)]
        ],
    )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--case", choices=CASES)
    args = p.parse_args()
    profiles(args.folder)
    for label in [args.case] if args.case else CASES:
        state = solve(label)
        survey(state, label, args.folder)
        if label in GRIDS:
            lower_end(state, label, args.folder)
        if label == "wire_finer":
            probes(state, args.folder)
        save(args.folder / f"sample-{label}.csv", list(observations(state, label)))
        del state


if __name__ == "__main__":
    main()
