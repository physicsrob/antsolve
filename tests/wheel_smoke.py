"""Checks run by check_wheel with the wheel as the only source of antsolve."""

import sys
from importlib.metadata import version
from pathlib import Path
from types import ModuleType


class BlockResearchImports:
    def find_spec(self, fullname, path=None, target=None):
        blocked = ("experiments", "compatibility", "PyNEC", "research", "tests", "scipy")
        if fullname.partition(".")[0] in blocked:
            raise ImportError(fullname)


def example(source):
    # Each block has to work when copied on its own.
    module = ModuleType("example")
    exec(source, vars(module))
    return module


def guide():
    import antsolve
    import torch

    vertical = example(sys.argv[3])
    if vertical.run.solver != "default" or vertical.run.subdivisions != 1:
        raise ValueError("unexpected method on the default deck path")
    for row, mhz, expected in zip(
        vertical.run.results,
        (144, 146, 148),
        (35.8254 - 0.4962j, 37.3580 + 5.2453j, 38.9532 + 10.9695j),
        strict=True,
    ):
        if (
            row.solver != "default"
            or row.frequency_mhz != mhz
            or abs(row.impedances[0] - expected) > 0.0001
            or row.observations[0].pattern.total_db.size != 91
        ):
            raise ValueError("incorrect vertical in standalone guide")
    mast = example(sys.argv[4])
    if mast.mesh.segment_count != 41:
        raise ValueError("unexpected mesh in standalone guide")
    for method in (antsolve.NEC2(), antsolve.DefaultSolver()):
        mast.solver = method
        delta = mast.gain_dbi(12, 15) - mast.gain_dbi(6, 15)
        torch.testing.assert_close(delta.item(), 6.112, atol=0.001, rtol=0)
        h = mast.h.detach().requires_grad_()
        (slope,) = torch.autograd.grad(mast.gain_dbi(h, 15), h)
        centered = (mast.gain_dbi(12.001, 15) - mast.gain_dbi(11.999, 15)) / 0.002
        torch.testing.assert_close(slope, centered, atol=1e-6, rtol=0)


def numeric_control():
    import antsolve
    import torch
    from antsolve.design import (
        MeshContactError,
        Point,
        SeriesLoad,
        Voltage,
        mesh_for,
        optimize_mesh,
        solve,
        wire,
    )
    from antsolve.design.diagnostics import mesh_change, power_balance

    # A separate numerical control compares two representations of the same wire.
    # Keep its physical feed span identical to segment 11 of the reference deck.
    run = antsolve.simulate("""CE Dipole
GW 1 21 0 0 -0.25 0 0 0.25 0.001
GE
FR 0 1 0 0 299.792458
EX 0 1 11 0 1 0
RP 0 37 8 1000 0 0 5 45
EN
""")
    (result,) = run.results
    (other,) = antsolve.compat.execute(run.program)
    impedance = result.impedances[0]
    if result.solver != "default" or abs(impedance - (85.0002 + 49.3462j)) > 0.0001:
        raise ValueError("incorrect Antsolve control dipole")
    if other.solver != "nec2" or abs(other.impedances[0] - (84.8163 + 48.0086j)) > 0.0001:
        raise ValueError("incorrect NEC-2 control dipole")

    def dipole(length):
        a, b = Point(0, 0, -0.25 / 21), Point(0, 0, 0.25 / 21)
        return {
            "lower": wire(Point(0, 0, -length / 2), a, radius=0.001),
            "upper": wire(b, Point(0, 0, length / 2), radius=0.001),
        }, Voltage(minus=a, plus=b)

    length = torch.tensor(0.50, dtype=torch.float64, requires_grad=True)
    mesh = mesh_for(*dipole(0.50), counts={"lower": (10,), "upper": (10,)})
    solution = solve(*dipole(length), mesh=mesh, frequency_hz=[299_792_458, 310e6])
    historical = antsolve.compat.solve(*dipole(length), mesh=mesh, frequency_hz=299_792_458)
    rE_theta, rE_phi = solution.far_field(azimuth_deg=0, elevation_deg=[0, 30])
    (slope,) = torch.autograd.grad(solution.impedance_ohm[0].real, length)
    (other_slope,) = torch.autograd.grad(historical.impedance_ohm.real, length)
    if abs(slope.item() - 545.1334) > 0.005 or abs(other_slope.item() - 535.38) > 0.005:
        raise ValueError("unexpected resistance derivative")
    if solution.solver != "default" or solution.subdivisions != 1:
        raise ValueError("unexpected method on the default design path")
    if solution.loads or solution.load_loss_w.count_nonzero().item():
        raise ValueError("unexpected wire load on the control antenna")

    # The first frequency and both elevations are in the deck's theta scan.
    torch.testing.assert_close(
        solution.impedance_ohm[0], torch.tensor(impedance, dtype=torch.complex128)
    )
    torch.testing.assert_close(
        historical.impedance_ohm, torch.tensor(other.impedances[0], dtype=torch.complex128)
    )
    for method in (antsolve.NEC2(), antsolve.DefaultSolver()):
        wires, source = dipole(0.50)
        load = SeriesLoad(source.minus, source.plus, resistance_ohm=7.5)
        study = optimize_mesh(
            wires,
            source,
            mesh=mesh,
            frequency_hz=299_792_458,
            loads=[load],
            solve=method.solve,
            max_solves=4,
            stability=0.2,
        )
        if not study.met or study.solution.solver != method.name:
            raise ValueError("failed to select a mesh for the loaded antenna")
        expected = impedance if method.name == "default" else other.impedances[0]
        torch.testing.assert_close(study.solution.impedance_ohm.item(), expected + 7.5)
    fields = torch.stack((rE_theta, rE_phi), dim=-1)
    (scan,) = result.observations
    torch.testing.assert_close(fields[0], torch.tensor(scan.values[[18, 12]]))
    spot = solve(*dipole(0.50), mesh=mesh, frequency_hz=310e6)
    torch.testing.assert_close(solution.impedance_ohm[1], spot.impedance_ohm)
    components = spot.far_field(azimuth_deg=0, elevation_deg=[0, 30])
    torch.testing.assert_close(fields[1], torch.stack(components, dim=-1))

    def resistance(length):
        s = solve(*dipole(length), mesh=mesh, frequency_hz=299_792_458)
        return s.impedance_ohm.real

    length_m, h = length.item(), 1e-5
    difference = (resistance(length_m + h) - resistance(length_m - h)) / (2 * h)
    torch.testing.assert_close(slope, difference, rtol=1e-6, atol=1e-6)
    torch.testing.assert_close(slope, torch.func.grad(resistance)(length.detach()))

    def historical_resistance(length):
        s = antsolve.compat.solve(*dipole(length), mesh=mesh, frequency_hz=299_792_458)
        return s.impedance_ohm.real

    difference = (historical_resistance(length_m + h) - historical_resistance(length_m - h)) / (
        2 * h
    )
    torch.testing.assert_close(other_slope, difference, rtol=1e-6, atol=1e-6)
    finer = spot.mesh.subdivide(wire_factor=2, drive_factor=2)
    if (
        finer.segment_count != 42
        or finer.drive_parts != 2
        or not issubclass(MeshContactError, ValueError)
    ):
        raise ValueError("unexpected subdivision or contact error type")
    again = solve(spot.wires, spot.source, mesh=finer, frequency_hz=spot.frequency_hz)
    angles = dict(azimuth_deg=0, elevation_deg=[0, 30])
    change = mesh_change(spot, again, **angles)
    if change.before_mesh is not spot.mesh or change.after_mesh is not finer:
        raise ValueError("mesh comparison lost the cuts")
    torch.testing.assert_close(change.frequency_hz, spot.frequency_hz)
    torch.testing.assert_close(change.delta_gain, again.gain(**angles) - spot.gain(**angles))
    balance = power_balance(solution)
    torch.testing.assert_close(balance.accepted_w[0].item(), result.solution.accepted)
    torch.testing.assert_close(balance.far_w, balance.accepted_w, rtol=1e-3, atol=0)
    live = antsolve.diagnostics.power_balance(solution)
    torch.testing.assert_close(live.radiated_w, balance.far_w)
    pattern = antsolve.diagnostics.pattern_power(result)
    torch.testing.assert_close(pattern.radiated_w, live.radiated_w[0].item(), rtol=1e-9, atol=0)


def close_wires():
    """Require the resolved field peak and its slope in both entry points."""
    import torch
    from antsolve import Galerkin
    from antsolve.design import Point, Voltage, mesh_for, wire

    solver = Galerkin()
    deck = """CE Sliding pair
GW 1 7 0 0 -7 0 0 7 .001
GW 2 7 .01 0 -6.3 .01 0 7.7 .001
GE
FR 0 1 0 0 7.1
EX 0 1 4 0 1
XQ
EN
"""
    z = solver.simulate(deck).results[0].impedances[0]
    if abs(z - (3.918285724897 - 315.421432974935j)) > 1e-7:
        raise ValueError("incorrect Antsolve impedance for close wires")
    offset = torch.tensor(700.0, dtype=torch.float64, requires_grad=True)
    shift = offset * 0.001
    a, b = Point(0, 0, -1), Point(0, 0, 1)
    source = Voltage(a, b)
    wires = {
        "lower": wire(Point(0, 0, -7), a, radius=0.001),
        "upper": wire(b, Point(0, 0, 7), radius=0.001),
        "slider": wire(Point(0.01, 0, shift - 7), Point(0.01, 0, shift + 7), radius=0.001),
    }
    mesh = mesh_for(wires, source, counts={"lower": (3,), "upper": (3,), "slider": (7,)})
    result = solver.solve(wires, source, mesh=mesh, frequency_hz=7.1e6)
    (slope,) = torch.autograd.grad(result.impedance_ohm.imag, offset)
    torch.testing.assert_close(result.impedance_ohm.item(), z, atol=1e-7, rtol=0)
    torch.testing.assert_close(slope.item(), -0.032499109625, atol=1e-7, rtol=0)


def cli():
    import antsolve
    from antsolve.__main__ import main

    try:
        main(["--version"])
    except SystemExit as exit_status:
        if exit_status.code != 0:
            raise
    else:
        raise ValueError("the version flag failed to exit")
    public = Path(sys.argv[2])
    program = antsolve.parse_program((public.parents[2] / "examples/half.nec").read_bytes())
    plan = antsolve.compat.wire_plan(program)
    *_, (a, b, c) = plan.solve()
    if abs(1 / (a + c)[plan.feeds[0]].item() - (84.8163 + 48.0086j)) > 0.0001:
        raise ValueError("incorrect tensor-plan feed")
    screen = (public / "guide10.nec").read_bytes()
    run = antsolve.compat.simulate(screen)
    saved = antsolve.compat.read_green(run.artifacts["NGF2D.NEC"], dialect="free")
    resume = antsolve.compat.simulate(screen.split(b"NX\n")[1], green=saved)
    for solved in (run, resume):
        (result,) = solved.results
        if (
            result.added_unknowns != 12
            or abs(result.impedances[0] - (93.27387 + 18.9954j)) > 0.0001
        ):
            raise ValueError("wrong saved-system continuation")
    plot = antsolve.simulate((public / "funet-ra10.nec").read_bytes())
    if len(plot.artifacts["PLTDAT.NEC"].splitlines()) != 362:
        raise ValueError("missing plot rows")
    boom = antsolve.compat.simulate((public / "funet-tonna.nec").read_bytes())
    if (
        len(boom.results[0].solution.currents) != 361
        or abs(boom.results[0].impedances[0] - (11.7143 - 16.3378j)) > 0.0001
    ):
        raise ValueError("incorrect boom junctions")
    for name, module in tuple(sys.modules.items()):
        if name.startswith("antsolve.") and not Path(module.__file__).is_relative_to(sys.argv[1]):
            raise ImportError(module.__file__)
    raise SystemExit(main(["--compat", "-"]))


def run():
    if not sys.flags.isolated:
        raise RuntimeError("use tests.check_wheel to run the isolated checks")
    sys.meta_path.insert(0, BlockResearchImports())
    sys.path.insert(0, sys.argv[1])
    import antsolve

    if not Path(antsolve.__file__).is_relative_to(sys.argv[1]):
        raise ImportError(antsolve.__file__)
    if version("antsolve") != antsolve.__version__:
        raise ValueError("installed version differs from the distribution")
    guide()
    numeric_control()
    close_wires()
    if "numba" in sys.modules:
        raise AssertionError("wire smoke checks imported Numba")
    cli()


if __name__ == "__main__":
    run()
