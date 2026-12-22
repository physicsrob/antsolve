"""Small live replays and consistency checks on all five tables."""

import csv
from pathlib import Path

import numpy as np

from .cases import default, single
from .observations import charge, surface_samples
from .slopes import derivatives
from .surface import green, wavenumber


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def impedance(row):
    return complex(float(row["r_ohm"]), float(row["x_ohm"]))


def check_archived_ports(results):
    """Confirm orientation, units and drive width against the existing wire study."""
    reference = rows(Path(__file__).parents[2] / "solvers/default/evidence/steps.csv")
    counts = dict(step14=21, step11=21, step19=21, low=35, high=51)
    for case, count in counts.items():
        for n in (1, 3):
            label = (
                f"step_{case[4:]}_2"
                if case.startswith("step")
                else f"taper_{n}_1_{case}_pec_thin_0"
            )
            entry = max(
                (
                    r
                    for r in reference
                    if r["case"] == label
                    and r["radii"] == "stepped"
                    and r["kernel"] == "thin"
                    and int(r["segments"]) == count * n
                ),
                key=lambda r: float(r["drive_m"]),
            )
            assert abs(impedance(results[case, "default", n]) - impedance(entry)) < 1e-6


def check_angular_average():
    """Direct separated-ring phase integral, including the radial projection's sign."""
    a, b, k = 0.002, 0.001, wavenumber(300)
    d2 = (a - b) ** 2 + 0.0007**2
    c = np.cos(2 * np.pi * np.arange(256) / 256)
    r = np.sqrt(d2 + 2 * a * b * (1 - c))
    g = np.exp(-1j * k * r) / r
    pair = green(np.array(a), np.array(b), np.array(d2), k, 24, True)
    np.testing.assert_allclose(pair, [g.mean(), (g * c).mean()], rtol=1e-11)


def check_fields(folder):
    fields = rows(folder / "fields.csv")
    assert len(fields) == 72
    data = {
        (r["case"], r["model"], int(r["scale"]), int(r["rho_mm"])): np.array(
            [complex(float(r[x + "_re"]), float(r[x + "_im"])) for x in ["Er", "Ez", "Hphi"]]
        )
        for r in fields
    }
    for case in ("step14", "step11", "step19"):
        for rho in (4, 10):
            ref = data[case, "shell", 12, rho][:2]

            def error(key, scale=3):
                return np.linalg.norm(data[case, key, scale, rho][:2] - ref) / np.linalg.norm(ref)

            assert error("shell", 6) < 0.001
            assert error("graded_rings") < min(error("graded"), error("default_rings"))
            assert max(error("graded"), error("default_rings")) < error("default")
    return data["step14", "shell", 6, 4]


def check_tips(folder):
    tips = rows(folder / "tips.csv")
    assert len(tips) == 21 and all(abs(float(r["zero_x_ohm"])) < 1e-5 for r in tips)
    shifts = {(r["case"], r["model"], int(r["scale"])): float(r["tip_extension_mm"]) for r in tips}
    for case, n in [("step14", 12), ("step19", 12), ("high", 6)]:
        fine = shifts[case, "shell", n]
        diff = shifts[case, "tied", n] - fine
        assert abs(shifts[case, "bridge", n] - fine) < diff
        half_mm = 250 if n == 12 else 5168.9
        assert abs(shifts[case, "default", 3] - fine) < 0.002 * half_mm
        assert abs(shifts[case, "tied", n // 2] - shifts[case, "shell", n // 2] - diff) < 0.001


def check(folder):
    if not __debug__:
        raise RuntimeError("Run these checks with assertions enabled")
    summary = rows(folder / "comparison.csv")
    assert len(summary) == 45
    results = {(r["case"], r["model"], int(r["scale"])): r for r in summary}
    assert len(results) == len(summary)
    check_archived_ports(results)
    check_angular_average()
    for r in summary:
        assert abs(float(r["zero_x_ohm"])) < 1e-5
        if r["model"] in ("shell", "bridge"):
            assert abs(float(r["power_error"])) < 1e-7
    for case in ["step14", "step11", "step19", "low", "high"]:
        n = 12 if case.startswith("step") else 6
        ref = results[case, "shell", n]
        for name, scale, limit in [
            ("shell", n // 2, 0.001),
            ("default", 1, 0.01),
            ("default", 3, 0.01),
        ]:
            compare = results[case, name, scale]
            assert abs(impedance(compare) / impedance(ref) - 1) < limit
            assert abs(float(compare["zero_mhz"]) / float(ref["zero_mhz"]) - 1) < limit / 5
        tied, bridge = (impedance(results[case, k, n]) for k in ["tied", "bridge"])
        assert abs(bridge - impedance(ref)) < abs(tied - impedance(ref))

    # The spectral code uses different coordinates, basis functions and quadrature.
    spectral = rows(Path(__file__).parents[2] / "galerkin/evidence/reference.csv")
    (reference,) = (
        r for r in spectral if r["frequency_hz"] == "299792458" and r["study"] == "reference"
    )
    tube = single(left_mm=1).mesh(12, 9)
    z = tube.solve(299.792458)["shell"][0]
    assert abs(z - impedance(reference)) < 0.005

    shape = single()
    mesh = shape.mesh(6, 7)
    base = mesh.solve(shape.mhz)
    fine = mesh.solve(shape.mhz, boost=3)
    for key, (z, current) in base.items():
        assert abs(z - impedance(results["step14", key, 6])) < 1e-6
        assert abs(z - fine[key][0]) < 5e-6
        if key != "shell":
            assert np.all(np.diff(current)[~mesh.axial] == 0)
    edges = rows(folder / "edge.csv")
    assert len(edges) == 3
    for face in ["axial_exponent", "radial_exponent"]:
        assert abs(float(edges[-1][face]) + 1 / 3) < 0.006
    current = base["shell"][1]
    q, *_ = charge(mesh, current, shape.mhz)
    np.testing.assert_allclose(
        q * 1e15, complex(float(edges[0]["q_re_fC"]), float(edges[0]["q_im_fC"])), rtol=1e-6
    )

    saved = check_fields(folder)
    check_tips(folder)
    point = surface_samples(mesh, current, "shell", order=16).fields(
        shape.mhz, shape.ends[-2], 0.004, angle=48
    )
    np.testing.assert_allclose(point, saved, rtol=1e-7)

    z, _ = default(shape, 3, 300)
    assert abs(z.item() - impedance(results["step14", "default", 3])) < 1e-6
    slopes = rows(folder / "slopes.csv")
    for axis, value in zip(("radius", "position"), derivatives(2.0)):

        def slope(model, scale, h):
            (r,) = (
                r
                for r in slopes
                if r["model"] == model
                and r["variable"] == axis
                and float(r["h_mm"]) == h
                and int(r["scale"]) == scale
                and float(r["left_mm"]) == 2
            )
            return complex(float(r["dr_ohm_per_mm"]), float(r["dx_ohm_per_mm"]))

        h = 0.005 if axis == "radius" else 0.25
        assert abs(value / slope("default", 3, h) - 1) < 1e-5
        assert abs(slope("shell", 6, h) / slope("shell", 12, h) - 1) < 0.002
    print("Tube tables, spectral control, step, quadrature, fields and slopes passed.")
