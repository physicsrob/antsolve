"""Recompute the main comparisons from saved CSVs, using only the standard library.

This checks the evidence quoted in the report. It never assembles a matrix
or changes a file. The individual studies contain the live numerical checks.
"""

from math import hypot
from pathlib import Path

from .figure6.compare import assessment
from .joint.evidence import number, read
from .offset.compare import report as offset_report

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def one(file, **keys):
    matches = [r for r in read(HERE / file) if all(r[k] == str(v) for k, v in keys.items())]
    require(len(matches) == 1, f"expected one row of {file} for {keys}, found {len(matches)}")
    return matches[0]


def material():
    for name, limit, max_spread in (("S", 1, 0.3), ("Tx", 3, 1), ("Tz", 3, 1)):

        def difference(file, case="anchor"):
            def value(mode):
                return number(one(file, mode=mode, case=case), name)

            return value("plate") - value("bare")

        ref = difference("plate/metal.csv")
        estimate = difference("joint/air.csv")
        omitted = difference("joint/air.csv", "omit")
        summary = one("joint/comparison.csv", quantity=name)
        error = 100 * abs(estimate / ref - 1)
        negative = 100 * abs(omitted / ref - 1)
        spread = sum(float(v) for key, v in summary.items() if key.startswith("spread_"))
        for key, v in (("combined_pct", spread), ("error_pct", error), ("omit_pct", negative)):
            require(abs(float(summary[key]) - v) < 1e-8, f"{name} {key} inconsistent")
        require(error < limit < negative and spread < max_spread, f"recheck the {name} decision")
        print(
            f"{name:2s}  difference {error:.3f}%   spread {spread:.3f}%   missing plate {negative:.1f}%"
        )


def loaded():
    shifts = []
    for metal, mm in (("bare", 0), ("plate", 0), ("plate", 10)):
        r = one("joint/motion.csv", metal=metal, voxel=20, shift_mm=mm)
        shifts.append(number(r, "dZ").imag)
    print(
        "Reactance added in the figure (Ω), bare, reflector, 10 mm closer",
        *(f"{x:.2f}" for x in shifts),
    )
    for tag in ("clear", "loss"):
        for metal in ("bare", "plate"):
            keys = dict(case="anchor", metal=metal, contrast=tag)
            v = one("joint/volume.csv", n=32, **keys)
            b = one("joint/boundary.csv", n=8, **keys)
            changes = []
            for r in (v, b):
                dz = number(r, "Z") - number(r, "Z0")
                require(abs(dz - number(r, "dZ")) < 1e-7, "reaction differs from port change")
                changes.append(dz)
                power = float(r["feed_W"])
                outgoing = float(r["radiated_W"]) + float(r["loss_W"])
                require(
                    power > 0 and abs(outgoing / power - 1) < 5e-5, "check power in " + str(keys)
                )
            discrepancy = 100 * abs(changes[1] / changes[0] - 1)
            require(discrepancy < 0.2, "the two material responses differ by more than 0.2%")
            if tag == "clear":
                plotted = shifts[int(metal == "plate")]
                require(abs(plotted / changes[0].imag - 1) < 0.002, "compare figure and fine grid")
            print(
                f"{tag:5s} {metal:5s}   ΔZ {changes[0]:+.4f} Ω   boundary difference {discrepancy:.3f}%"
            )

    checks = [
        r
        for r in read(HERE / "joint/energy.csv")
        if r["method"] == "volume8" and r["lossless"] == "False"
    ]
    require(len(checks) == 3, "missing local flux rules")
    err = max(abs(float(r["inward_W"]) / float(r["interior_W"]) - 1) for r in checks)
    require(err < 2e-5, "compare local flux and dissipated power")
    print(f"Largest local flux discrepancy on the 8³ grid {100 * err:.4f}%")


def reception():
    for table, n in (("receive.csv", 8), ("receive-small.csv", 4)):
        rows = read(HERE / "joint" / table)
        require(len(rows) == n, f"missing rows in {table}")
        for r in rows:
            tx = number(r, "tx")
            require(abs(number(r, "rx") / tx - 1) < 1e-4, f"receive reciprocity {r}")
            dz = tx - number(r, "air")
            require(abs(number(r, "change") - dz) < 1e-12, "inconsistent change")
            require(abs(number(r, "cube") / dz) > 0.05, "omitted radiation was not detected")
            if table == "receive-small.csv":
                require(
                    abs(number(r, "centered") / number(r, "slope") - 1) < 1e-4,
                    "receive sensitivity",
                )
    for pol in ("p", "q"):
        for quantity in ("change", "slope"):

            def value(method, n):
                r = one("joint/receive.csv", method=method, n=n, polarization=pol)
                return number(r, quantity)

            v, b = value("volume", 24), value("boundary", 6)
            error = 100 * abs(b / v - 1)
            spread = 100 * (abs(v - value("volume", 16)) + abs(b - value("boundary", 4))) / abs(v)
            require(max(error, spread) < 2, f"receive protocol unresolved for {pol} {quantity}")
            print(f"{pol} {quantity:6s}   field difference {error:.3f}%   spread {spread:.3f}%")


def conductors():
    public = one("reflector/public.csv", subdivisions=1, cells=16, graded=1, flip=0)
    prior = one("../solvers/default/evidence/reflector.csv", solver="default", patches=256)
    radiated = float(public["air_w"])
    components = sum(float(public[k + "_w"]) for k in ("wire", "sheet", "interference"))
    require(abs(components / radiated - 1) < 1e-8, "check interference power")
    before = float(prior["air_w"]) / float(prior["accepted_w"])
    after = radiated / float(public["accepted_w"])
    print(f"Reflector, radiation / accepted power {100 * before:.2f}% → {100 * after:.4f}%")
    ref = one("clearance/ladder.csv", ny=64, nz=64, n=64, order=16)
    coarse = one("clearance/mixed.csv", focus=0)
    nearer = one("reflector/gap-focus.csv", gap_mm=15, cells=24)
    x = float(ref["dX"])
    y = float(nearer["dX_dgap_ohm_m"])
    print(
        f"Plate slope, coarse {float(coarse['dX']):+.2f}, focused {y:+.2f}, reference {x:+.2f} Ω/m"
    )

    a = one(
        "attachment/box.csv",
        position="center",
        mhz=1140,
        top=21,
        sides=11,
        intervals=16,
        lifted_mm=0,
    )
    b = one("bond/center.csv", case="fine")
    print(
        f"Minimum conductance on box {float(a['min_G_uS']):+.2f} µS → {float(b['min_G_pS']):+.2f} pS"
    )


def offset():
    table = HERE / "offset/comparison.csv"
    require(offset_report() == table.read_text(), "recompute the tilted-wire comparison")
    for row in read(table):
        delta = float(row["method_difference_pct"])
        print(f"Tilted wire, {row['quantity']:2s} difference {delta:.3f}%   {row['decision']}")


def ground():
    cases = read(HERE / "lowwire/reference.csv")
    require(
        len({(r["medium"], r["height_mm"]) for r in cases}) == len(cases) == 5,
        "check the five combinations of medium and height",
    )
    limits = {"z": 0.01, "field": 0.01, "air": 0.02}
    columns = {
        "z": ("r_ohm", "x_ohm"),
        "field": ("phi_real", "phi_imag", "theta_real", "theta_imag"),
        "air": ("air_w",),
    }
    for method in ("default", "ring"):
        passed = 0
        for ref in cases:
            medium, h = ref["medium"], ref["height_mm"]
            r = one("lowwire/comparison.csv", medium=medium, height_mm=h, arm=24, method=method)
            errors = {}
            for field, names in columns.items():
                delta = hypot(*(float(r[k]) - float(ref[k]) for k in names))
                error = delta / hypot(*(float(ref[k]) for k in names))
                require(abs(error - float(r[field])) < 1e-9, f"check low-wire {field}")
                errors[field] = error
            passed += all(errors[k] < limit for k, limit in limits.items())
            if medium == "sea" and float(h) == 3:
                print(f"Sea 3 mm, {method} impedance error {100 * errors['z']:.4f}%")
        print(f"Low wire, {method} meets all three limits in {passed}/{len(cases)} cases")


def feeder():
    rows = read(HERE / "doublet/evidence/reserved_probe.csv")
    for basis, count in (("CD", 12), ("local", 8)):
        trials = [r for r in rows if r["space"] == basis]
        require(len(trials) == count, "missing reserved feeder comparison")
        require(all(float(r["exchange_m"]) == -2.0 for r in trials), "wrong feeder geometry")
        for mode in ("cm", "dm"):
            bands = {int(r["bands"]) for r in trials if r["mode"] == mode}
            require(len(bands) == count // 2, "missing independent margins in " + mode)

        def hits(field):
            return sum(float(r[field + "_z_m"]) == float(r["peak_z_m"]) for r in trials)

        print(
            f"Reserved doublet {basis}, field peaks {hits('field')}/{count}, "
            f"raw voltage peaks {hits('voltage')}/{count}"
        )


def graph():
    output, ranges = assessment()
    require(output == (HERE / "figure6/comparison.csv").read_text(), "regenerate graph comparison")
    peak = one("figure6/comparison.csv", n=26)
    (lo, hi), _ = ranges[0.6]
    print(
        f"Published cube near 266 MHz, impedance discrepancy {float(peak['complex_miss_pct']):.2f}%"
    )
    print(f"Calculated ΔG {peak['delta_g_us']} µS, graph estimate {lo:.1f} to {hi:.1f} µS")
    volume = complex(float(peak["r_ohm"]), float(peak["x_ohm"]))
    row = one("peak/results.csv", case="degree-finer", eps=2)
    surface = complex(float(row["r"]), float(row["x"]))
    print(
        f"Cube surface vs volume {abs(surface - volume):.2f} Ω, surface ΔG {float(row['dg_us']):.2f} µS"
    )
    air = one("peak/results.csv", case="uniform", eps=1)
    loaded = one("peak/results.csv", case="uniform", eps=2)
    print(
        f"Coarse surface ΔG {float(loaded['dg_us']):.2f} µS, air residual {float(air['dg_us']):.2f} µS"
    )


if __name__ == "__main__":
    material()
    loaded()
    reception()
    conductors()
    offset()
    ground()
    feeder()
    graph()
