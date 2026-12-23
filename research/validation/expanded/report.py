"""Regenerate the joined tables and check the quantities used in the guide."""

from argparse import ArgumentParser
from collections import Counter
from itertools import chain, pairwise
from math import sqrt
from statistics import mean

from ..paired.native import rows
from ..paired.report import require
from . import beam, cube, materials, metals, results, routed
from .engines import C, HERE, LAB, WIRES
from .rods import OSU

SOLVERS = ("nec2", "opennec", "default", "ek")


def liquids(programs):
    by_case = {r["case"]: r for r in programs if r["source"] == "SPEAG 2013"}
    for f in (835, 900, 2450):
        head, body = (by_case[f"{f} MHz, {material}"] for material in ("head", "body"))
        yield results.compare(
            "SPEAG 2013",
            f"{f} MHz, body minus head",
            "Liquid substitution",
            "ohm",
            *(body[k] - head[k] for k in ("measured", *WIRES, "default")),
            metal="wire graded, half-space",
            default_model="wire graded, half-space",
        )


def comparisons():
    measured = list(results.measured_programs())
    return list(
        chain(
            measured,
            results.beamwidths(),
            liquids(measured),
            materials.dipole(),
            materials.belgrade(),
            materials.jacket_loop(),
            materials.blocks(),
            metals.york(),
            metals.brown(),
            beam.patterns(),
        )
    )


def average(samples, solver, rms=False):
    diff = [abs(r[solver] - r["measured"]) for r in samples]
    return sqrt(mean(e**2 for e in diff)) if rms else mean(diff)


def group(data, source, q=None, model=None):
    return [
        r
        for r in data
        if r["source"] == source
        and (q is None or r["quantity"] == q)
        and (model is None or r["default_model"] == model)
    ]


def check_materials(data):
    for level in ("1", "2"):
        dots = [r for r in materials.dipole(level) if r["unit"] == "mS"]
        require(
            Counter(d["quantity"] for d in dots) == {"G": 16, "B": 24}, "8 inch markers"
        )
        print(
            "Jacketed dipole",
            level,
            "mean mS",
            *[round(average(dots, k), 3) for k in SOLVERS],
        )
        bare, coat = (materials.rod_zeros(case, level) for case in ("bare", "coated"))
        require(
            all(bare[k] == coat[k] for k in ("nec2", "ek")),
            "bare control must not shift",
        )
        rods = list(materials.belgrade(level))
        diffs = rods[-1]
        require(
            diffs["quantity"] == "Drop in B zero (sampled)"
            and round(diffs["measured"], 2) == 18.45
            and abs(diffs["nec2"]) < 0.11,
            "sampled markers",
        )
        print(
            "Belgrade",
            level,
            "sampled MHz",
            *[round(diffs[k], 3) for k in SOLVERS],
            "dense",
            *[round(bare[k] - coat[k], 3) for k in SOLVERS],
        )
    zeros = group(data, materials.BLOCK, "Resonance shift")
    require(
        len(zeros) == 2 and all(r[k] == 0 for r in zeros for k in WIRES),
        "block controls",
    )
    for r in zeros:
        print(
            r["case"],
            "block % measured, strip, thesis",
            *(round(r[k], 2) for k in ("measured", "default", "published")),
        )
    require(
        all(r["default"] is None for r in group(data, materials.LOOP)),
        "coated loop unsupported",
    )
    for r in data:
        require((r["published"] is None) == (not r["published_model"]), r["case"])
        if r["source"] in (materials.LOOP, materials.DIPOLE) or (
            r["source"] == materials.ROD
            and not r["case"].startswith("bare,")
            and r["case"] != "bare"
        ):
            require(
                r["opennec_model"] == materials.LD7
                and r["nec2_and_ek_model"] == materials.OMITTED,
                r["case"],
            )


def check_routed(data):
    """Keep the thin-layer check on the same subset for every solver."""
    dipole = group(data, materials.DIPOLE)
    dots, axial = dipole[:-1], dipole[-1]
    observed = rows(LAB / "eight/ordinates.csv")
    for grid in routed.GRIDS:
        saved = rows(HERE / f"routed-{grid}.csv")
        zero = saved.pop()
        require(
            zero["component"] == "zero"
            and zero["mesh"] == grid
            and abs(float(zero["B_mS"])) < 1e-6
            and abs(float(zero["MHz"]) - axial["default"]) < 0.012,
            zero,
        )
        eligible = []
        for dot, obs, row in zip(dots, observed, saved, strict=True):
            f = C * float(obs["x"]) / OSU
            q = dot["quantity"]
            require(
                float(row["MHz"]) == f
                and row["mesh"] == grid
                and row["component"] == obs["component"] == q,
                row,
            )
            if f > routed.MAX_MHZ:
                require(row["G_mS"] == row["B_mS"] == "", row)
                continue
            eligible.append(dict(dot, routed=float(row[q + "_mS"])))
        require(
            Counter(r["quantity"] for r in eligible) == {"G": 11, "B": 18},
            "assembly jacket coverage",
        )
        worst = max(abs(r["default"] - r["routed"]) for r in eligible)
        require(worst < (0.01 if grid == "standard" else 0.001), grid)
        print(
            "General jacket",
            grid,
            "MHz",
            round(float(zero["MHz"]), 4),
            "max difference from axial (mS)",
            round(worst, 6),
            "29-dot mean, bare, LD 7, axial, general",
            *[round(average(eligible, k), 4) for k in (*SOLVERS[:3], "routed")],
        )


def check_pipes(data):
    controls = group(data, metals.BROWN, "Impedance with surface control")
    require(
        len(controls) == 12
        and all(r["nec2"].real < 0 and r["opennec"].real < 0 for r in controls),
        "preserve negative resistances of the coarse patch attempts",
    )
    scans = rows(HERE / "pipes-default.csv") + rows(HERE / "pipes-native.csv")
    checks = Counter(
        (r["solver"], r["level"], r["diameter"]) for r in scans if r["role"] == "scan"
    )
    require(len(checks) == 70 and set(checks.values()) == {23}, "upper-zero scans")
    counts = Counter()
    for s, level, d in checks:
        trace = {
            int(r["height"]): float(r["X"])
            for r in scans
            if r["role"] == "scan"
            and (r["solver"], r["level"], r["diameter"]) == (s, level, d)
        }
        require(set(trace) == set(range(66, 199, 6)), "scan spacing")
        brackets = [
            (a, b) for a, b in pairwise(sorted(trace)) if trace[a] >= 0 > trace[b]
        ]
        roots = [
            float(r["height"])
            for r in scans
            if r["role"] == "crossing"
            and (r["solver"], r["level"], r["diameter"]) == (s, level, d)
        ]
        require(
            len(brackets) == len(roots) <= 1
            and all(a < x < b for (a, b), x in zip(brackets, roots, strict=True)),
            (s, level, d, roots),
        )
        counts[s, level] += len(roots)
    require(
        counts["default", "1"] == 10 and counts["nec2", "1"] == 9, "missing crossings"
    )
    for level in ("1", "2"):
        diameter = group(list(metals.brown(level)), metals.BROWN, "Impedance")
        require(len(diameter) == 12, "pipe length samples")
        print(
            "Wide cylinder",
            level,
            "mean ohms",
            *[round(average(diameter, k), 2) for k in SOLVERS],
        )
    rods = group(data, metals.YORK)
    for part in (rods[:6], rods[-4:]):
        print(
            "York",
            len(part),
            "mean ohms",
            *[round(average(part, k), 2) for k in SOLVERS],
        )


def check_cube():
    series = list(cube.data())
    for fig in ("6", "7", "8"):
        run = [r for r in series if r["figure"] == fig]
        plain = [
            r for r in run if "<" not in r["measured_dBsm"] + r["default_kernel_dBsm"]
        ]
        require(
            len(run) == 27 and len(plain) == (25 if fig == "8" else 27), "clipped nulls"
        )

        def distances(key, selected):
            return [
                abs(
                    float(r["measured_dBsm"].removeprefix("<"))
                    - float(r[key].removeprefix("<"))
                )
                for r in selected
            ]

        change = max(
            abs(float(r["default_kernel_dBsm"]) - float(r["kernel_6_per_side_dBsm"]))
            for r in plain
        )
        for key in ("default_kernel_dBsm", "authors_CDM_dBsm"):
            e = distances(key, plain)
            print(
                "Cube",
                fig,
                key,
                "ordinary mean, max, all at plot floor",
                *(round(v, 3) for v in (mean(e), max(e), mean(distances(key, run)))),
            )
        require(change < 0.05, "cube mesh movement")
    return series


def check(write=False):
    data = comparisons()
    require(
        len(data) == 487 and len(set(r["source"] for r in data)) == 14,
        "comparison inventory",
    )
    require(
        all(
            r[k] is not None
            for r in data
            for k in SOLVERS[:3]
            if r["source"] != materials.LOOP and r["quantity"] != "Upper X zero height"
        ),
        "missing replay",
    )
    print("Order: NEC-2, OpenNEC, Antsolve, NEC-2 EK")
    for source, q, model in (
        ("NBS TN 688", "Forward gain relative to folded dipole", None),
        ("NBS TN 1089", "Minimum loss", None),
        ("N6LF QEX 2009", "Feed impedance", None),
        ("SPEAG 2013", "Feed impedance", None),
        ("SPEAG 2013", "Liquid substitution", None),
        ("Iizuka and King", "Terminal reflection", "tube m=3"),
    ):
        seq = group(data, source, q, model)
        print(
            source,
            q,
            *[round(average(seq, k, source == "Iizuka and King"), 4) for k in SOLVERS],
        )
    for m in ("1", "2"):
        seq = [r for r in data if r["published_model"] == "NEC-5 model " + m]
        require(len(seq) == 16, "box readings")
        print(
            "Box", m, *[round(average(seq, k), 3) for k in (*SOLVERS[:3], "published")]
        )
    check_materials(data)
    check_routed(data)
    check_pipes(data)
    beam.check()
    cube_data = check_cube()
    for target, payload in (
        (results.OUTPUT, results.csv_text(data)),
        (beam.TARGET, beam.csv_text()),
        (cube.TARGET, cube.csv_text()),
    ):
        if write:
            target.write_text(payload, encoding="utf-8")
        require(target.read_text(encoding="utf-8") == payload, f"stale {target.name}")
    print(
        f"{len(data)} comparison rows, {len(list(beam.map_data()))} sphere map readings"
        f" and {len(cube_data)} cube scattering readings"
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    check(p.parse_args().write)
