"""Measure physical and software invariants on small, self-contained antennas.

Run with --check to exit nonzero on an unmet invariant. Each measurement
is independent of the archived numbers. No reference solver is required.
"""

import argparse
import json
import math
from pathlib import Path
import platform
import warnings

import numpy as np
import torch

import antsolve
from antsolve.design import PerfectGround, Point, Soil, Voltage, mesh_for, optimize_mesh, solve, wire


def _parts(z):
    return [float(z.real), float(z.imag)]


def _dipole(height, *, half=0.25, offset=0.0, reverse=False):
    """Two round arms with a 20 mm active span. Move the right tip in y."""
    a, b = Point(-0.01, 0, height), Point(0.01, 0, height)
    left, right = Point(-half, 0, height), Point(half, offset, height)

    def arm(p, q):
        return wire(q, p, radius=0.001) if reverse else wire(p, q, radius=0.001)

    return {"left": arm(left, a), "right": arm(b, right)}, Voltage(a, b)


def _mesh(layout, n):
    return mesh_for(*layout, counts={"left": (n,), "right": (n,)})


def _upward(solution, order):
    """Integrate intensity over the air hemisphere in cos(theta) and azimuth."""
    u, w = np.polynomial.legendre.leggauss(order)
    deg = solution.radians_per_degree
    et, ep = solution.far_field(
        elevation_deg=90 - np.arccos((u[:, None] + 1) / 2) / deg,
        azimuth_deg=np.arange(2 * order) * math.pi / (order * deg),
    )
    intensity = (et.abs().square() + ep.abs().square()) / (2 * solution.wave_impedance_ohm)
    return (intensity.sum(-1).numpy() @ w).item() * math.pi / (2 * order)


@torch.no_grad()
def power():
    """A passive, lossless wire cannot supply more than the accepted power to air."""
    bad = []
    rows = []

    def observe(s):
        pin = s.accepted_power_w.item()
        p, q = (_upward(s, n) for n in (24, 48))
        model = s.ground_model or "perfect"
        if isinstance(s.ground, Soil):
            model += f" (er={s.ground.epsilon_r:g}, sigma={s.ground.conductivity_s_per_m:g} S/m)"
        name = f"{model} at {s.source.plus.z:g} m on {s.mesh.segment_count} segments"
        rows.append(
            dict(
                case=name,
                impedance_ohm=_parts(s.impedance_ohm.item()),
                accepted_w=pin,
                upward_w=[p, q],
                fraction=q / pin if pin > 0 else None,
            )
        )
        if abs(p - q) > 1e-5 * max(abs(p), abs(q)):
            bad.append(f"{name} needs finer angular integration")
        if pin <= 0:
            bad.append(f"{name} has nonpositive input power")
        elif q > 1.001 * pin:
            bad.append(f"{name} exceeds the passive power bound")
        elif isinstance(s.ground, PerfectGround) and abs(q / pin - 1) > 0.001:
            bad.append(f"{name} fails the perfect-ground control")

    layout = _dipole(0.7, half=5.1)
    soil = Soil(80, 4)
    hz = 14.2e6
    with warnings.catch_warnings(record=True) as notes:
        warnings.simplefilter("always", antsolve.AccuracyWarning)
        seed = _mesh(layout, 10)
        study = optimize_mesh(
            *layout,
            mesh=seed,
            ground=soil,
            frequency_hz=hz,
            stability=0.01,
            directions=((90, 30), (90, 60)),
            max_solves=4,
        )
        observe(study.solution)
        for n in (20, 40, 80):
            observe(solve(*layout, mesh=_mesh(layout, n), ground=soil, frequency_hz=hz))
        observe(solve(*layout, mesh=seed, frequency_hz=hz, ground=soil, ground_model="sommerfeld"))
        observe(solve(*layout, mesh=seed, frequency_hz=hz, ground=PerfectGround()))
        observe(solve(*_dipole(0.6, half=5.1), mesh=seed, frequency_hz=hz, ground=soil))
        less_conductive = optimize_mesh(
            *_dipole(0.45, half=5.1),
            mesh=seed,
            ground=Soil(20, 0.03),
            frequency_hz=hz,
            stability=0.01,
            directions=((90, 30), (90, 60)),
            max_segments=168,
        )
        observe(less_conductive.solution)
        # A second path through a uniform RP grid, including the horizon.
        deck = Path(__file__).with_name("low-dipole.nec").read_bytes()
        run = antsolve.simulate(deck)
        (result,) = run.results
        pattern = result.observations[0].pattern
        fraction = pattern.average_gain * pattern.solid_angle_sr / (4 * math.pi)
        if fraction > 1.001:
            bad.append("deck RP exceeds the passive power bound")
    return (
        dict(
            met=study.met,
            worst_change=study.selected.worst,
            less_conductive_met=less_conductive.met,
            less_conductive_worst_change=less_conductive.selected.worst,
            deck_fraction=fraction,
            deck_impedance_ohm=_parts(result.impedances[0]),
            warnings=[str(w.message) for w in notes],
            measurements=rows,
        ),
        bad,
    )


def _offset_response(h, n):
    cuts = {reverse: _mesh(_dipole(h, reverse=reverse), n) for reverse in (True, False)}

    def at(t, reverse=False):
        return solve(
            *_dipole(h, offset=t, reverse=reverse),
            frequency_hz=300e6,
            mesh=cuts[reverse],
            ground=Soil(13, 0.005),
            ground_model="sommerfeld",
        ).impedance_ohm

    def slope(reverse):
        t = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        z = at(t, reverse)
        (dr,) = torch.autograd.grad(z.real, t, retain_graph=True)
        (dx,) = torch.autograd.grad(z.imag, t)
        return z.item(), complex(dr.item(), dx.item())

    z, g = slope(False)
    other, backwards = slope(True)
    eps = 1e-6
    plus, minus = at(eps).item(), at(-eps).item()
    bad = []
    if abs(z - other) > 1e-8 or abs(plus - minus) > 1e-8:
        bad.append(f"impedance changed under reversal or reflection at {h:g} m, {n} cuts")
    if abs(g - backwards) > 1e-4:
        bad.append(f"orientation-dependent slope at {h:g} m, {n} cuts")
    return (
        dict(
            height_m=h,
            cuts_per_arm=n,
            impedance_ohm=_parts(z),
            reversal_change_ohm=abs(z - other),
            slope_ohm_m=_parts(g),
            reversed_slope_ohm_m=_parts(backwards),
            right_slope_ohm_m=_parts((plus - z) / eps),
            left_slope_ohm_m=_parts((z - minus) / eps),
            centered_slope_ohm_m=_parts((plus - minus) / (2 * eps)),
        ),
        bad,
    )


def sensitivity():
    """Reversing the descriptions of the arms must preserve an impedance derivative."""
    rows, bad = [], []
    for h, n in ((0.05, 5), (0.05, 10), (0.05, 15), (0.30, 5)):
        row, failures = _offset_response(h, n)
        rows.append(row)
        bad.extend(failures)
    return rows, bad


def repeat():
    """Compare the field list in the RC2 design guide with a complete replay."""
    layout = _dipole(0.05)
    original = solve(
        *layout,
        frequency_hz=300e6,
        ground=Soil(13, 0.005),
        ground_model="sommerfeld",
        mesh=_mesh(layout, 10),
    )

    def rebind(**options):
        s = original
        return solve(
            s.wires,
            s.source,
            mesh=s.mesh,
            ground=s.ground,
            loads=s.loads,
            frequency_hz=s.frequency_hz,
            subdivisions=s.subdivisions,
            **options,
        )

    z = original.impedance_ohm.item()
    plain = rebind().impedance_ohm.item()
    complete = rebind(ground_model=original.ground_model).impedance_ohm.item()
    if abs(complete - z) > 1e-8:
        return {}, ["replaying all recorded settings changed the impedance"]
    # The default reflection setting is intentional. This is evidence for
    # the documentation review, not an assertion that defaults must change.
    return (
        dict(
            original_ohm=_parts(z),
            omitting_ground_model_ohm=_parts(plain),
            relative_change=abs(plain / z - 1),
            full_replay_change_ohm=abs(complete - z),
        ),
        [],
    )


def pair_cases():
    others = {
        "single": "",
        "separate": "GW 2 11 -.25 .05 0 .25 .05 0 .001",
        "same_cuts": "GW 2 11 -.25 0 0 .25 0 0 .001",
        "different_cuts": "GW 2 12 -.25 0 0 .25 0 0 .001",
        "crossing": "GW 2 11 .028 -.25 0 .028 .25 0 .001",
        "close": "GW 2 11 -.25 .004 0 .25 .004 0 .001",
        "small_tilt": "GW 2 11 -.25 .004 0 .25 .0040008 0 .001",
    }
    for name, second in others.items():
        wires = "GW 1 11 -.25 0 0 .25 0 0 .001"
        if second:
            wires += "\n" + second
        text = f"CE\n{wires}\nGE\nFR 0 1 0 0 300\nEX 0 1 6 0 1\nXQ\nEN\n"
        yield name, text


def tap_cases():
    for count in (9, 10, 11, 39, 40, None):
        # The last case declares the physical tap on a pair of five-cut legs.
        right = (
            f"GW 2 {count} .01 0 0 .25 0 0 .001"
            if count
            else "GW 2 5 .01 0 0 .13 0 0 .001\nGW 2 5 .13 0 0 .25 0 0 .001"
        )
        text = f"""CE
GW 1 10 -.25 0 0 -.01 0 0 .001
{right}
GW 3 1 -.01 0 0 .01 0 0 .001
GW 4 10 .13 0 0 .13 .22 0 .001
GE
FR 0 1 0 0 300
EX 0 3 1 0 1
XQ
EN
"""
        yield count, text


def tap():
    """Change the cuts of one arm of a dipole carrying a perpendicular branch."""
    rows, bad = [], []
    connected = {}
    for count, text in tap_cases():
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", antsolve.AccuracyWarning)
            try:
                (result,) = antsolve.simulate(text).results
            except antsolve.DeckError as exc:
                if count is None or count % 2 == 0:
                    raise
                rows.append(dict(cuts=count, rejection=str(exc)))
                continue
        degree = sum(
            math.dist(p, (0.13, 0, 0)) < 1e-10
            for w in result.execution.model.wires
            for p in (w.a, w.b)
        )
        alerts = [str(w.message) for w in caught if issubclass(w.category, antsolve.AccuracyWarning)]
        rows.append(
            dict(
                cuts=count or "5 + 5",
                degree=degree,
                impedance_ohm=_parts(result.impedances[0]),
                warnings=alerts,
            )
        )
        if count is None or count % 2 == 0:
            if degree != 3:
                bad.append(f"missing connection at a shared node on {count or '5 + 5'} cuts")
            connected[count] = result.impedances[0]
        elif degree != 3 and not alerts:
            bad.append(f"branch at x=0.13 m silently left open on {count} cuts")
    if abs(connected[10] - connected[None]) > 1e-8:
        bad.append("an explicit split changed the connected ten-cut result")

    # In the physical API a shared point is an explicit connection,
    # independent of numerical cuts. Check both wiring descriptions.
    arms, drive = _dipole(0.0)
    junction = Point(0.13, 0, 0)
    arms["branch"] = wire(junction, Point(0.13, 0.22, 0), radius=0.001)
    counts = {"left": (10,), "right": (9,), "branch": (10,)}
    try:
        mesh_for(arms, drive, counts=counts)
    except ValueError as exc:
        rejection = str(exc)
        if "contact" not in rejection:
            raise
    else:
        rejection = None
        bad.append("the physical API accepted an undeclared tap")
    arms["right"] = wire(drive.plus, junction, Point(0.25, 0, 0), radius=0.001)
    counts["right"] = (5, 5)
    mesh = mesh_for(arms, drive, counts=counts)
    explicit = solve(arms, drive, frequency_hz=300e6, mesh=mesh).impedance_ohm.item()
    if abs(explicit - connected[None]) > 1e-8:
        bad.append("explicitly wired deck and physical layout disagree")
    return dict(deck=rows, physical_rejection=rejection, physical_ohm=_parts(explicit)), bad


def geometry():
    """Vary only the second wire of the same small deck."""
    rows, bad = {}, []
    for name, text in pair_cases():
        with warnings.catch_warnings(record=True) as notes:
            warnings.simplefilter("always", antsolve.AccuracyWarning)
            try:
                (result,) = antsolve.simulate(text).results
            except antsolve.DeckError as exc:
                if name not in ("same_cuts", "different_cuts", "crossing"):
                    raise
                row = dict(rejection=str(exc))
            else:
                row = dict(
                    impedance_ohm=_parts(result.impedances[0]),
                    max_current_a=float(abs(result.solution.currents).max()),
                )
                if name in ("same_cuts", "different_cuts"):
                    bad.append(f"duplicate conductor accepted with {name}")
        notes = [str(w.message) for w in notes if issubclass(w.category, antsolve.AccuracyWarning)]
        row["warnings"] = notes
        if name in ("crossing", "close", "small_tilt") and not notes and "rejection" not in row:
            bad.append(f"{name} received no diagnostic")
        rows[name] = row
    return rows, bad


def corners():
    """Translate an inverted V without changing the requested cuts."""

    def vee(x):
        a, b = Point(x - 0.01, 0, 0), Point(x + 0.01, 0, 0)
        half = 0.24 * math.cos(math.pi / 4)
        z = -0.24 * math.sin(math.pi / 4)
        return {
            "left": wire(Point(x - 0.01 - half, 0, z), a, radius=0.001),
            "right": wire(b, Point(x + 0.01 + half, 0, z), radius=0.001),
        }, Voltage(a, b)

    first, moved = vee(0.0), vee(1.0)
    seed, new = _mesh(first, 10), _mesh(moved, 10)

    def impedance(layout, mesh):
        return solve(*layout, frequency_hz=300e6, mesh=mesh).impedance_ohm.item()

    z = impedance(first, seed)
    diff = abs(z - impedance(moved, new))
    control = abs(z - impedance(moved, seed))
    bad = []
    if control > 1e-7:
        bad.append("impedance changed in the fixed-mesh translation control")
    if seed.corner_joints != new.corner_joints:
        bad.append("a rigid translation changed the corner classification")
    return (
        dict(
            corners=[seed.corner_joints, new.corner_joints],
            changed_mesh_delta_ohm=diff,
            fixed_mesh_delta_ohm=control,
        ),
        bad,
    )


CASES = {
    "power": power,
    "sensitivity": sensitivity,
    "geometry": geometry,
    "tap": tap,
    "corners": corners,
    "repeat": repeat,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case", choices=CASES, action="append", help="run just this control, repeatable"
    )
    parser.add_argument("--check", action="store_true", help="fail on any reported violation")
    args = parser.parse_args()
    measurements, issues = {}, {}
    for name in dict.fromkeys(args.case or CASES):
        data, failures = CASES[name]()
        measurements[name] = data
        if failures:
            issues[name] = failures
    versions = dict(
        python=platform.python_version(),
        antsolve=antsolve.__version__,
        torch=torch.__version__,
        numpy=np.__version__,
    )
    print(
        json.dumps(
            dict(versions=versions, violations=issues, measurements=measurements),
            allow_nan=False,
            indent=2,
        )
    )
    return int(args.check and bool(issues))


if __name__ == "__main__":
    raise SystemExit(main())
