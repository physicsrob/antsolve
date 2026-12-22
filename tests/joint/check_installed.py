"""Exercise a verified wheel or its installation with the optional C++17 compiler.

    python -I tests/joint/check_installed.py path/to/the.whl
    python -I tests/joint/check_installed.py path/to/the.whl --placement
    python -I tests/joint/check_installed.py path/to/the.whl --assemblies
    python -I tests/joint/check_installed.py path/to/the.whl --fields

This is a separate check so ordinary wheel validation stays compiler-free.
"""

from argparse import ArgumentParser
import csv
from math import isclose, pi
import os
from pathlib import Path
import re
import runpy
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch


class BlockResearch:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.partition(".")[0] in {
            "experiments",
            "compatibility",
            "research",
            "tests",
            "scipy",
        }:
            raise ImportError(fullname)


def exercise():
    import torch
    from antsolve import DefaultSolver
    from antsolve.solvers.joint import cube, dipole, sheet

    port = dipole((0, 0, -0.25), (0, 0, 0.25), 0.001, 0.5 / 21, around=4)
    reflector = sheet((-0.15, 0, 0), 0.5, 4)
    block = cube((-0.075, 0.025, 0.155), 0.08, 2)
    frequency = 299_792_458
    solver = DefaultSolver()

    with patch.dict(os.environ, CXX=str(Path.cwd() / "no-compiler")):
        try:
            solver.solve_surfaces(port, frequency_hz=frequency)
        except RuntimeError as error:
            if "C++17" not in str(error):
                raise
        else:
            raise AssertionError("a fresh process should require the optional compiler")

    shifts = torch.zeros((3, 3), dtype=torch.float64, requires_grad=True)
    eps = torch.tensor(2 - 0.2j, dtype=torch.complex128, requires_grad=True)
    result = solver.solve_surfaces(
        port, frequency_hz=frequency, sheets=(reflector,), solid=block, epsilon_r=eps, shifts=shifts
    )
    if not (result.impedance.isfinite() and result.impedance.real > 0):
        raise AssertionError("invalid feed impedance")
    motion, material = torch.autograd.grad(result.impedance.imag, (shifts, eps))
    if not (
        motion.isfinite().all() and material.isfinite() and motion[2, 0] > 0 and material.real > 0
    ):
        raise AssertionError("unexpected reactance derivative")
    with torch.no_grad():
        ray = torch.tensor([[1.0, 0.0, 0.0]], dtype=torch.float64)
        near = result.near_field(ray)
        for field in (*near, result.far_field(ray)):
            if field.shape != (1, 3) or not field.isfinite().all() or field.norm() == 0:
                raise AssertionError("expected a finite nonzero field")
    print(f"Verified surface solve, fields and gradients. Z = {result.impedance.item():.5f} ohm")


def assembly():
    """Compile all remaining kernels from the archive and couple both body types."""
    import torch
    from antsolve import DefaultSolver, diagnostics
    from antsolve.solvers.joint import (
        Jacket,
        TubePath,
        cube,
        ring_current,
        round_dipole,
        sheet,
    )

    path = TubePath((0, 0, -0.16), (0, 0, 1))
    path.line(0.15, 4).line(0.02, 2, drive=True).line(0.07, 3)
    bent = path.arc(0.02, (1, 0, 0), 3).line(0.06, 3).port(0.001, m=2)
    second = round_dipole((0, 0.1, -0.16), (0, 0.1, 0.16), 0.001, 0.02, arm=5)
    system = DefaultSolver().prepare_surfaces(
        (bent, second),
        frequency_hz=300e6,
        passive_metals=(sheet((-0.15, 0, 0), 0.35, 3),),
        solids=(cube((-0.08, 0, 0.06), 0.05, 1), cube((-0.06, 0, -0.03), 0.05, 1)),
        conductivity=(58e6, 58e6, None),
        order=8,
    )
    eps = (2 - 0.2j, 3 - 0.1j)
    y = system.admittance_matrix(epsilon_r=eps)
    torch.testing.assert_close(diagnostics.reciprocity(y).delta, y - y.T)
    torch.testing.assert_close(
        diagnostics.minimum_conductance_s(y), torch.linalg.eigvalsh(y.real).min()
    )
    if (y - y.T).norm() > 1e-8 * y.norm() or torch.linalg.eigvalsh(y.real).min() <= 0:
        raise AssertionError("nonreciprocal or nonpassive ports")
    shifts = torch.zeros((5, 3), dtype=torch.float64, requires_grad=True)
    a, b = system.solve_drives(((1, 0), (1, -0.3j)), epsilon_r=eps, shifts=shifts)
    torch.testing.assert_close(a.current, y[:, 0])
    torch.testing.assert_close(b.current, y @ b.voltage)
    p = b.absorbed_powers(order=8)
    heat = b.conductor_losses
    if p.shape != (2,) or p.min() <= 0 or heat.shape != (3,) or heat[:2].min() <= 0 or heat[2] != 0:
        raise AssertionError("invalid heating on a separate body")
    total = p.sum() + heat.sum() + b.radiated_power(order=10)
    torch.testing.assert_close(total, b.accepted_power, rtol=1e-4, atol=1e-12)
    (g,) = torch.autograd.grad(total, shifts)
    if not g.isfinite().all() or (g.norm(dim=1) == 0).any() or g.sum(0).norm() > 1e-7 * g.norm():
        raise AssertionError("invalid displacement sensitivities")
    with torch.no_grad():
        if not ring_current(b.currents[0], 5, 0.4).isfinite():
            raise AssertionError("invalid ring current")
        fields = b.near_field(((0.3, 0, 0),))
        if not all(v.isfinite().all() and v.norm() > 0 for v in fields):
            raise AssertionError("invalid exterior field")
    print("Verified multiple feeds, bends, conductivity and two separate dielectrics.")
    # Exercise the cylindrical and annular charge integrations from the
    # installed package, including interaction with the faceted reflector.
    radius = torch.tensor(0.0015, dtype=torch.float64, requires_grad=True)
    coated = system.solve(
        voltage=(1, -0.3j),
        epsilon_r=eps,
        jacket=(Jacket(radius, 2.3 - 0.01j), Jacket(0.0014, 3 - 0.02j), None),
    )
    watts = coated.jacket_losses
    if watts.shape != (3,) or not (watts[:2] > 0).all() or watts[2] != 0:
        raise AssertionError("invalid heating on the insulated conductors")
    with torch.no_grad():
        total = coated.dissipated_power(order=8) + coated.radiated_power(order=10)
        torch.testing.assert_close(total, coated.accepted_power, rtol=1e-4, atol=1e-12)
        check = diagnostics.power_balance(coated, orders=(8, 10))
        torch.testing.assert_close(
            check.radiated_w + check.dissipated_w, total, rtol=1e-4, atol=1e-12
        )
    (slope,) = torch.autograd.grad(watts.sum(), radius)
    if not slope.isfinite() or slope == 0:
        raise AssertionError("invalid sensitivity to insulation thickness")
    print("Verified coupled jackets, heat and a live radius.")


def closed_loop():
    """Check periodic current and real work across a straight-to-bend seam."""
    import torch
    from antsolve import DefaultSolver
    from antsolve.solvers.joint import Jacket, TubePath, ring_current

    east, north = (1, 0, 0), (0, 1, 0)
    loop = TubePath((0, 0, 0), east).line(0.016, 2, drive=True)
    loop.arc(0.006, north, 1).arc(0.006, (-1, 0, 0), 1).line(0.016, 2)
    loop.arc(0.006, (0, -1, 0), 1).arc(0.006, east, 1)
    feed = loop.port(0.0009, m=1, closed=True)
    system = DefaultSolver().prepare_surfaces(feed, frequency_hz=1.5e9, order=6)
    state = system.solve()
    body = state.currents[0]
    seam = ring_current(body, 0, 0)
    if not (state.accepted_power > 0 and seam.abs() > 0):
        raise AssertionError("expected a passive closed loop with nonzero seam current")
    torch.testing.assert_close(seam, ring_current(body, body.surface.panels - 1, 1))
    torch.testing.assert_close(
        state.radiated_power(order=8), state.accepted_power, rtol=1e-8, atol=0
    )
    coated = system.solve(jacket=Jacket(0.0018, 2.3 - 0.01j))
    if not (coated.jacket_losses[0] > 0 and coated.current != state.current):
        raise AssertionError("expected the continuous loop jacket to absorb power")
    torch.testing.assert_close(
        coated.radiated_power(order=8) + coated.jacket_losses[0],
        coated.accepted_power,
        rtol=1e-8,
        atol=0,
    )
    print("Verified closed round loop, seam current, jacket heat and radiation.")


def interfaces():
    """Use public imports from the wheel and cross module boundaries."""
    import torch
    from antsolve import DefaultSolver
    from antsolve.design import Soil
    from antsolve.solvers.axial import CoaxialFeed
    from antsolve.solvers.joint import (
        BondedRod,
        GroundLayer,
        LayeredBox,
        LayeredGround,
        TubeProfile,
        bonded_rod,
    )

    # Exercise both a finite interior interface and a layered reflector
    # with one frequency and derivative. Neither material touches metal.
    profile = TubeProfile(0.002)
    profile.line(0.08, 3).line(0.01, 1, drive=True).step(0.001).line(0.08, 3)
    antenna = profile.build((-0.085, 0, 0.15), (1, 0, 0))
    panel = LayeredBox((0, 0.08, 0.15), (0.04, 0.08, 0.04), (1, 2, 1), axis=1, interfaces=(0.08,))
    ground = LayeredGround((GroundLayer(0.002, 3.7),), Soil(13, 0.005))
    eps = torch.tensor([2.1, 4.0], dtype=torch.float64, requires_grad=True)
    tx = DefaultSolver().solve_surfaces(
        antenna.ports, frequency_hz=600e6, ground=ground, solid=panel, epsilon_r=eps, order=8
    )
    (slope,) = torch.autograd.grad(tx.impedance.real, eps)
    if not slope.isfinite().all() or (slope == 0).any():
        raise AssertionError("each slab must contribute a finite derivative")
    if not 0 < tx.power_split(order=10).ground < tx.accepted_power:
        raise AssertionError("invalid power into the two-layer ground")
    rod = bonded_rod(0.1, 0.1, 0.060, 0.0008, 0.0075, height=0.1, grounded=True)
    if not isinstance(rod, BondedRod):
        raise AssertionError("rod constructor did not provide a measurable seam")
    coax = DefaultSolver().solve_monopole(
        height=0.125,
        radius=0.0005,
        frequency_hz=599.6e6,
        screen_radius=0.1,
        feed=CoaxialFeed(pin_radius=0.000625, wall_radius=0.002095, epsilon_r=2.1),
    )
    if abs(coax.impedance.item() - (23.64 + 12.29j)) > 0.01:
        raise AssertionError("coaxial feed example disagrees with the packaged solver")
    print("Verified stepped metal, adjoining slabs, layered ground and coaxial feed.")


def feeder_currents():
    """Build the guide installation and reproduce the five measured-pair stations."""
    import numpy as np
    import torch
    from antsolve import DefaultSolver, diagnostics
    from antsolve.solvers.joint import TubePath, subdivide_tube
    from antsolve.solvers.joint.feeder import pair_currents

    root = Path(__file__).resolve().parents[2]
    demo = runpy.run_path(str(root / "examples/ladder_fed_doublet.py"))
    antenna, site, jacket = demo["installation"]()
    first, second = antenna.legs()
    if first == second or site.unknowns != 2521 or jacket.outer_radius != 0.0015:
        raise AssertionError("the insulated doublet differs from the documented installation")
    tube = antenna.surface
    z = tube.frame(np.arange(tube.panels), 0.5)[0][:, 2]
    local = subdivide_tube(antenna, np.where((1.3 <= z) & (z <= 4.2), 4, 1))
    if local.surface.panels <= tube.panels or local.legs() != antenna.legs():
        raise AssertionError("the local mesh lost a feeder leg")
    if not isclose(local.drive @ local.surface.length, 1, abs_tol=1e-14):
        raise AssertionError("subdivision changed the applied voltage")
    same, _, _ = demo["installation"](wire_factor=4)
    np.testing.assert_array_equal(same.surface.origin, local.surface.origin)
    np.testing.assert_array_equal(same.drive, local.drive)

    # Images of the 250 mm rods, driven with 1 V above the plane. Build the
    # test independently so a checkout import cannot provide a missing kernel.
    up = (0, 0, 1)
    left, right = (TubePath((x, 0, -0.25), up) for x in (-0.02, 0.02))
    left.line(0.24, 12).line(0.02, 2, drive=True).line(0.24, 12)
    right.line(0.24, 12).line(0.02, 2).line(0.24, 12)
    tx = DefaultSolver().solve_surfaces(
        left.port(0.003175, m=1),
        passive_metals=(right.tube(0.003175, m=1),),
        frequency_hz=300e6,
        voltage=2.0,
        order=10,
        mutual_order=8,
    )
    with (root / "research/validation/ladder/rods.csv").open(newline="") as f:
        rows = [
            row
            for row in csv.DictReader(f)
            if (row["case"], row["solver"], row["variant"]) == ("open250", "default", "nominal")
        ]
    angles = [float(row["beta_z_rad"]) for row in rows]
    if angles != [0.25, 0.5, 0.75, 1.0, 1.25]:
        raise AssertionError("missing measured-pair stations")
    planes = [angle / (2 * pi) for angle in angles]
    pair = pair_currents(tx, (0, 0), (1, 0), planes, direction=up)
    for name, current in (("I1", pair.first), ("I2", pair.second)):
        expected = [complex(float(r[name + "_re_mA_V"]), float(r[name + "_im_mA_V"])) for r in rows]
        torch.testing.assert_close(
            1000 * current,
            torch.tensor(expected, dtype=torch.complex128),
            rtol=1e-7,
            atol=1e-9,
        )
    check = diagnostics.power_balance(tx, orders=(12, 24))
    torch.testing.assert_close(check.radiated_w, check.accepted_w, rtol=1e-8, atol=1e-12)
    print("Verified the doublet installation and five complex current pairs on open rods.")


def placement():
    """Compare reverse AD with a forward tangent and an independent static projection."""
    import torch

    torch.set_num_threads(1)
    root = Path(__file__).resolve().parents[2]
    guide = root / "docs/dielectrics.md"
    demo = root / "examples/place_block.py"
    with (root / "experiments/lab/loops/installed/projected.csv").open(newline="") as f:
        reference = list(csv.DictReader(f))
    steps = runpy.run_path(str(demo))["steps"]
    for row, actual in zip(reference, steps(), strict=True):
        for name, value in zip(("mm", "dX_ohm", "slope_ohm_per_mm"), actual, strict=True):
            if not isclose(value, float(row[name]), rel_tol=1e-6, abs_tol=1e-7):
                raise AssertionError(f"{name} drifted from the recorded search at {row['mm']} mm")
        print("Verified placement step", actual)
    setup, tangent, loss = re.findall(r"```python\n(.*?)\n```", guide.read_text("utf-8"), re.S)
    env = {}
    for snippet in (setup, tangent, loss):
        exec(compile(snippet, str(guide), "exec"), env)
    for key, name in (("added", "dX_ohm"), ("slope", "slope_ohm_per_mm")):
        if not isclose(env[key].item(), float(reference[0][name]), rel_tol=1e-6):
            raise AssertionError(f"guide and search disagree on {key}")
    heat, flux = env["heat_w"].item(), env["inward_w"].item()
    if not (heat > 0 and isclose(heat, flux, rel_tol=1e-3)):
        raise AssertionError("check the two heat calculations in the guide")
    if not isclose(env["feed_w"].item(), env["radiated_w"].item() + heat, rel_tol=1e-3):
        raise AssertionError("guide power discrepancy above 0.1%")


def assembly_examples():
    """Check both new examples and the reverse gradient against saved forward AD."""
    import torch

    torch.set_num_threads(1)
    root = Path(__file__).resolve().parents[2]
    folder = root / "experiments/assembly/predictions"

    def record(name):
        with (folder / name).open(newline="") as f:
            return next(csv.DictReader(f))

    def compare(actual, expected):
        if not abs(actual - expected) < 2e-7 * abs(expected) + 1e-12:
            raise AssertionError(f"assembly example changed from {expected} to {actual}")

    def z(row, key):
        return complex(float(row[key + "_re"]), float(row[key + "_im"]))

    guide = root / "docs/assemblies.md"
    pair, bend, loop, refinement, residual = re.findall(
        r"```python\n(.*?)\n```", guide.read_text("utf-8"), re.S
    )
    env = {}
    for snippet in (pair, bend):
        exec(compile(snippet, str(guide), "exec"), env)
    with (folder / "copper-fine.csv").open(newline="") as f:
        cases = {r["drive"]: r for r in csv.DictReader(f)}
    for key in ("equal", "opposite"):
        r = cases[key]
        solution = env[key]
        compare(solution.accepted_power.item(), float(r["accepted_w"]))
        for n, heat in enumerate(solution.conductor_losses, 1):
            compare(heat.item(), float(r[f"heat{n}_w"]))
    expected = sum(float(cases["opposite"][f"dheat{n}_wm"]) for n in (1, 2)) / 1000
    compare(env["slope"].item(), expected)
    del solution, env

    env = {}
    exec(compile(loop, str(guide), "exec"), env)
    body, current = env["loop"], env["ring_current"]
    compare(current(body, 0, 0).item(), current(body, body.surface.panels - 1, 1).item())
    if not env["state"].impedance.real > 0:
        raise AssertionError("expected positive radiation resistance for the square loop")

    env = {}
    exec(compile(refinement, str(guide), "exec"), env)
    report = env["report"]
    if report.unresolved != ("heat_nW",) or [s.met for s in report.changes["heat_nW"]] != [
        False,
        True,
    ]:
        raise AssertionError("refinement example should require another wall mesh")
    env = {}
    exec(compile(residual, str(guide), "exec"), env)
    field = env["field"]
    if not (
        0 <= field.omitted_v_m < field.total_v_m and 0 <= field.ring_change_v_m < field.total_v_m
    ):
        raise AssertionError("inspect the PEC residual on the round dipole")
    del env

    demo = runpy.run_path(str(root / "examples/feeder_clearance.py"))
    for file, gap, copper, order in (
        ("site-copper-fine.csv", 50, True, None),
        ("crossing-fine.csv", 4.44, False, 9),
    ):
        r = record(file)
        compare(gap / 1000, float(r["gap_m"]))
        model = demo["antenna"](copper=copper, refine=True, support_order=order)
        bare, loaded, fraction, slope = demo["measure"](model, gap)
        compare(bare.impedance.item(), z(r, "Z0"))
        compare(loaded.impedance.item(), z(r, "Z"))
        compare(fraction, float(r["R"]))
        compare(slope, float(r["dR"]) / 1000)
        for h, key in zip(loaded.conductor_losses, ("wire_w", "support_w"), strict=True):
            compare(h.item(), float(r[key]))
        with torch.no_grad():
            compare(loaded.radiated_power(order=10).item(), float(r["radiated_w"]))
        del model, bare, loaded

    demo = runpy.run_path(str(root / "examples/two_blocks.py"))
    with (root / "experiments/lab/loops/installed/blocks.csv").open(newline="") as f:
        (r,) = csv.DictReader(f)
    alone, added, both = demo["measure"](demo["antenna"](refine=True))
    compare(alone.item(), z(r, "B_Z") - z(r, "air_Z"))
    compare(added.item(), z(r, "air_Z") + z(r, "dZ") - z(r, "A_Z"))
    for h, tag in zip(both.absorbed_powers(order=10), "AB", strict=True):
        compare(h.item(), float(r[f"heat_{tag}_W"]))
    print(
        "Verified assembly guide, copper heating slope, support example and two-block interaction."
    )


def fields():
    """Check the cylindrical feed and one complete reflecting assembly."""
    import torch
    from antsolve import DefaultSolver
    from antsolve.design import Soil
    from antsolve.solvers.axial import AirGap, Jacket
    from antsolve.solvers.joint import box, round_dipole

    torch.set_num_threads(1)
    with patch.dict(os.environ, CXX=str(Path.cwd() / "no-compiler")):
        er = torch.tensor(2.3, dtype=torch.float64, requires_grad=True)
        coated = DefaultSolver().solve_dipole(
            length=0.5,
            radius=0.001,
            frequency_hz=285e6,
            feed=AirGap(0.002, 0.0005),
            jacket=Jacket(0.0015, er - 0.05j, start=0.003, end=0.245),
        )
        torch.testing.assert_close(
            coated.radiated_power() + coated.absorbed_power(),
            coated.accepted_power,
            rtol=1e-3,
            atol=0,
        )
        (slope,) = torch.autograd.grad(coated.impedance.imag, er)
        if not slope.isfinite() or slope == 0 or not coated.absorbed_power() > 0:
            raise AssertionError("check the touching jacket or its material derivative")
    wire = round_dipole((-0.19, 0, 0.21), (0.19, 0, 0.21), 0.002, 0.012, m=0, arm=6, parts=2)
    medium = box((0.025, 0.175, 0.23), (0.08, 0.06, 0.1), (2, 1, 2))
    heights = torch.zeros((2, 3), dtype=torch.float64, requires_grad=True)
    tx = DefaultSolver().solve_surfaces(
        wire,
        solid=medium,
        epsilon_r=3 - 0.2j,
        frequency_hz=325e6,
        shifts=heights,
        ground=Soil(13, 0.005),
    )
    power = tx.power_split(order=10)
    heat = tx.absorbed_power()
    torch.testing.assert_close(power.total + heat, tx.accepted_power, rtol=1e-4, atol=0)
    (motion,) = torch.autograd.grad(power.ground_evanescent + heat, heights)
    if not (
        motion.isfinite().all() and (motion[:, 2] != 0).all() and heat > 0 and power.ground > 0
    ):
        raise AssertionError("invalid reflected field or ground power")
    print("Verified a touching jacket, a physical feed and a dielectric assembly over soil.")


def guide_sections(name):
    """Keep the bindings after each step, even when a name such as tx is reused."""
    filename = Path(__file__).resolve().parents[2] / "docs" / name
    env = {}
    for code in re.findall(r"```python\n(.*?)\n```", filename.read_text("utf8"), re.S):
        exec(compile(code, str(filename), "exec"), env)
        yield env.copy()


def fixture_examples():
    """Check the examples against the values printed alongside the snippets."""
    from math import pi

    def expect(value, printed, digits=3):
        z = value.item()
        if not abs(z - printed) <= 10**-digits:
            raise AssertionError(f"guide prints {printed}, solver returned {z}")

    local, moved = guide_sections("coaxial-feed.md")
    expect(local["result"].impedance, 23.64 + 12.29j, 2)
    expect(abs(moved["remote"].reflection), abs(local["result"].reflection.item()), 10)

    base, offset = guide_sections("bond.md")
    expect(1000 * base["low"].current[0], 42.668 + 11.974j)
    expect(1000 * base["high"].current[1], 27.948 + 7.317j)
    expect(1000 * base["raised"].rim_current(base["high"].currents[0]), 34.732 + 8.012j)
    expect(1000 * offset["tx"].current, 20.216 + 2.273j)
    del base, offset

    block, liquid = guide_sections("material-interfaces.md")
    expect(block["state"].impedance, 56.555 - 62.823j)
    tx = liquid["state"]
    if not 0 < tx.power_split(order=12).ground < tx.accepted_power:
        raise AssertionError("invalid power entering the liquid and wall")

    step, joints = guide_sections("tube-junctions.md")
    expect(step["state"].impedance, 83.809 + 29.854j)
    current = step["current"]
    charge = (current[19] - current[20]) / (2j * pi * 300e6)
    expect(1e15 * charge, -2.58 - 11.36j, 2)
    if any(len(joints[name].ports) != 1 for name in ("tee", "block")):
        raise AssertionError("each three-arm joint should have one driven arm")
    print("Verified the coaxial, bonded rod, material interface and stepped tube guides.")


def field_examples():
    """Run the site and insulation guides in isolation with the packaged methods."""
    import torch

    torch.set_num_threads(1)
    root = Path(__file__).resolve().parents[2]
    examples = root / "examples"
    records = root / "experiments/field"

    def guide(name):
        return list(guide_sections(name))[-1]

    def table(name):
        with (records / name).open(newline="") as f:
            return list(csv.DictReader(f))

    def complex_value(row, column):
        return complex(float(row[column + "_re"]), float(row[column + "_im"]))

    def expect(value, row, column, *, phasor=False):
        expected = complex_value(row, column) if phasor else float(row[column])
        if not abs(value - expected) <= 1e-6 * abs(expected) + 1e-11:
            raise AssertionError(f"field guide differs for {column}, {value} vs {expected}")

    # These two positions use the projected dielectric operator. Preserve
    # the original panel records for their pre-correction comparisons.
    with (root / "experiments/lab/loops/installed/wall.csv").open(newline="") as f:
        wall_air, wall_soil = csv.DictReader(f)
    if (wall_air["case"], wall_soil["case"]) != ("air", "soil"):
        raise AssertionError("unexpected guide wall records")

    sys.path.insert(0, str(examples))
    try:
        env = guide("insulation.md")
        rows = {r["label"]: r for r in table("insulated/level1.csv")}
        for case in ("bare", "coated"):
            expect(env[case].impedance.item(), rows[case], "Z", phasor=True)
        expect(env["coated"].absorbed_power().item(), rows["coated"], "heat_W")
        partial = env["insulated"]
        if not (partial.jacket_losses[0] > 0 and partial.current != env["unwrapped"].current):
            raise AssertionError("expected heating and loading from the two loose sleeves")
        torch.testing.assert_close(
            partial.radiated_power(order=12) + partial.dissipated_power(),
            partial.accepted_power,
            rtol=1e-6,
            atol=1e-13,
        )
        del env
        stages = list(guide_sections("feeder-site.md"))
        env = next(step for step in stages if "split" in step)
        wall = wall_air
        change = (env["loaded"].impedance - env["bare"].impedance).item()
        expect(change, wall, "dZ", phasor=True)
        expect(env["loaded"].absorbed_power().item(), wall, "heat_W")
        soil = table("soil/nominal_fine.csv")[1]
        expect(env["tx"].impedance.item(), soil, "Z", phasor=True)
        for name, key in (
            ("radiated", "sky_w"),
            ("ground_propagating", "prop_w"),
            ("ground_evanescent", "evan_w"),
        ):
            expect(getattr(env["split"], name).item(), soil, key)
        line = next(step for step in stages if "rms" in step)
        ratio = line["rms"].common / line["rms"].differential
        if not isclose(ratio.item(), 0.237, abs_tol=0.0005):
            raise AssertionError("unbalanced feeder current differs from the guide")
        tank = next(step["tx"] for step in stages if "tank" in step)
        energy = tank.power_split(order=12)
        if not 0 < energy.ground < tank.accepted_power:
            raise AssertionError("invalid transmitted power at 2450 MHz")
        torch.testing.assert_close(energy.total, tank.accepted_power, rtol=1e-5, atol=1e-12)
        del env, stages, line, ratio, tank, energy

        # Compare the example's scalar reverse derivative against the
        # forward tangent of both components of the complex slope.
        from feeder_wall import antenna, measure
        from antsolve.design import Soil

        wall = wall_soil
        model = antenna(ground=Soil(13, 0.005))
        bare, loaded, slope = measure(model, 200)
        target = complex_value(wall, "dZ")
        tangent = complex_value(wall, "dy_Z")
        expected = (target.conjugate() * tangent).real / (abs(target) * 1000)
        if not isclose(slope, expected, rel_tol=1e-5, abs_tol=1e-10):
            raise AssertionError(f"wall detuning slope {slope} differs from {expected} ohm/mm")
        with torch.no_grad():
            expect((loaded.impedance - bare.impedance).item(), wall, "dZ", phasor=True)
            expect(loaded.absorbed_power().item(), wall, "heat_W")
            expect(loaded.power_split(order=10).total.item(), wall, "outgoing_W")
        del loaded, bare, model
        site = root / "experiments/sleeve/site"
        with (site / "copper_guide.csv").open(newline="") as f:
            (copper,) = csv.DictReader(f)
        with (site / "tolerances-guide.csv").open(newline="") as f:
            (tolerances,) = csv.DictReader(f)
        env = guide("insulated-doublet.md")
        base, loaded = env["base"], env["loaded"]
        expect(base.impedance.item(), copper, "base_Z", phasor=True)
        expect((loaded.impedance - base.impedance).item(), copper, "dZ", phasor=True)
        expect(loaded.accepted_power.item(), copper, "feed_W")
        expect(env["flow"].radiated.item(), copper, "sky_W")
        expect(env["flow"].ground_propagating.item(), copper, "prop_W")
        expect(env["flow"].ground_evanescent.item(), copper, "evan_W")
        expect(env["wall_heat"].item(), copper, "wall_W")
        expect(loaded.jacket_losses.item(), copper, "jacket_W")
        expect(loaded.conductor_losses.item(), copper, "metal_W")
        expect(env["stock"].item(), tolerances, "dX_dcoat")
        expect(env["wall"].item() * 1000, copper, "dy_Z_im")
        torch.testing.assert_close(env["accounted"], loaded.accepted_power, rtol=1e-4, atol=0)
    finally:
        sys.path.pop(0)
    print("Verified the insulated dipole, feeder, and wall in air and over soil.")


def check(target, *, with_placement=False, with_assemblies=False, with_fields=False):
    if not sys.flags.isolated:
        raise RuntimeError("run with python -I to exclude the checkout and PYTHONPATH")
    sys.meta_path.insert(0, BlockResearch())
    sys.path.insert(0, str(target))
    previous = Path.cwd()
    with TemporaryDirectory() as caller:
        os.chdir(caller)
        try:
            exercise()
            assembly()
            closed_loop()
            fields()
            interfaces()
            if with_placement:
                placement()
            if with_assemblies:
                assembly_examples()
            if with_fields:
                feeder_currents()
                field_examples()
                fixture_examples()
            for name, module in tuple(sys.modules.items()):
                if name == "antsolve" or name.startswith("antsolve."):
                    if not Path(module.__file__).is_relative_to(target):
                        raise ImportError(module.__file__)
            if list(Path(caller).iterdir()):
                raise AssertionError("the surface solver created files in the caller's directory")
        finally:
            os.chdir(previous)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("target", type=Path)
    cli.add_argument("--placement", action="store_true", help="also run the guide and search")
    cli.add_argument(
        "--fields", action="store_true", help="run the insulation, feeder and fixture guides"
    )
    cli.add_argument(
        "--assemblies", action="store_true", help="run the close pair and both refined examples"
    )
    args = cli.parse_args()
    check(
        args.target.resolve(strict=True),
        with_placement=args.placement,
        with_assemblies=args.assemblies,
        with_fields=args.fields,
    )
