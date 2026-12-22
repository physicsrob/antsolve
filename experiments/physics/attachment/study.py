"""Small falsification checks and the full box and cavity evidence tables."""

from argparse import ArgumentParser
from csv import DictReader, DictWriter
from pathlib import Path

import numpy as np

from . import box, cavity


HERE = Path(__file__).resolve().parent


def save(name, rows):
    path = HERE / name
    with path.open("w", newline="") as f:
        writer = DictWriter(f, tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


def boxes(full):
    with (HERE.parents[1] / "solvers/default/evidence/box-power.csv").open() as f:
        archive = {
            (r["position"], int(r["frequency_mhz"]), int(r["top"]), int(r["segments"])): r
            for r in DictReader(f)
        }

    cases = [box.Case()]
    if full:
        cases.extend(
            [
                box.Case(intervals=8),
                box.Case(top=11, intervals=8),
                box.Case(top=11),
                box.Case(sides=7),
                box.Case(sides=15),
                box.Case("corner", 1180, 11),
                box.Case("corner", 1180),
                box.Case("corner", 1200),
                box.Case(lifted_mm=10),
                box.Case(top=0, sides=0),
            ]
        )
    data, reactions = [], []
    for c in cases:
        refined = c in (box.Case(), box.Case("corner", 1180))
        row, terms = box.measure(c, refine=refined)
        if not c.lifted_mm and c.sides in (0, 11):
            key = (c.position if c.top else "bare", c.mhz, c.top, c.intervals)
            reference = archive[key]
            for part in ("G_mS", "B_mS"):
                np.testing.assert_allclose(row["base_" + part], float(reference[part]), atol=2e-9)
            # The archive integrates a sampled polar grid by Simpson's rule.
            np.testing.assert_allclose(row["base_point"], float(reference["ratio_72"]), atol=1e-7)
        if refined:
            assert row["angular_delta"] < 1e-9
            assert row["spatial_delta"] < 1e-9
            assert row["min_G_uS"] < -4 and row["P_rad_at_min_uW"] > 1
            assert row["base_local"] > 1.01 and row["raised_local"] < 0.99
            assert row["exchange_0_22p5"] > 0.03
            assert row["exchange_22p5_37p5"] < 0.002
            for key, name in (("base", "base_mW"), ("raised", "raised_mW")):
                np.testing.assert_allclose(
                    sum(v[name] for v in terms), row[key + "_G_mS"] / 2, atol=1e-9
                )
            assert abs(terms[0]["real_gap_mS"] + 1j * terms[0]["imag_gap_mS"]) < 1e-9
            reactions.extend([{**vars(c), **term} for term in terms])
        if c == box.Case():
            assert abs(row["base_point"] - row["base_local"]) < 1e-5
            assert row["base_finite"] > 1.029
        if not c.top:
            assert abs(row["base_point"] - 1) < 1e-4 and row["exchange_0_22p5"] < 1e-12
        data.append(row)
    return data, reactions


def cavities(full):
    data = []
    for n in (8, 16, 32, 64) if full else (8, 16):
        row = cavity.measure(cavity.Cavity(axial=n))
        if data:
            for key in ("interior", "exterior", "trace_max", "mode_error", "radiation_nW"):
                assert row[key] < 0.65 * data[-1][key]
        data.append(row)
    if full:
        for b in (0.002, 0.006):
            data.append(cavity.measure(cavity.Cavity(64, b)))
        data.append(cavity.measure(cavity.Cavity(64, radial=9)))
        data.append(cavity.measure(cavity.Cavity(64), order=16, angle=24))
        for row in data[3:]:
            assert row["mode_error"] < 0.00017
            assert row["trace_max"] < 0.008
            assert row["line_only_nW"] > 100 * row["radiation_nW"]
        for key in ("trace_max", "mode_error", "sv_last_ohm"):
            np.testing.assert_allclose(data[3][key], data[-1][key], rtol=0.0002)
    for row in data:
        assert row["optical_error"] < 1e-9 and row["transpose_error"] < 1e-12
        assert row["sv_next_ohm"] > 100 * row["sv_last_ohm"]
        assert row["cut_nW"] > 1000 * row["radiation_nW"]
        assert row["cut_sv_last_ohm"] > 100 * row["sv_last_ohm"]
    return data


def exchanges():
    rows = []
    for case, x in (
        (box.Case(), 75),
        (box.Case(), 150),
        (box.Case(lifted_mm=10), 75),
        (box.Case(top=0, sides=0), 75),
    ):
        records = list(box.exchange(case, x))
        if case == box.Case() and x == 75:
            assert records[0]["exchange"] > 0.04
            assert records[1]["exchange"] > 0.01
        if not case.top:
            assert max(r["exchange"] for r in records) < 1e-10
        rows.extend(records)
    return rows


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true", help="one frozen box and two cavity meshes")
    mode.add_argument("--write", action="store_true", help="check and regenerate all evidence")
    mode.add_argument("--exchange", action="store_true", help="regenerate dipole exchange only")
    args = parser.parse_args()
    if args.write or args.exchange:
        save("exchange.csv", exchanges())
        print("Passed four dipole exchange controls.")
    if args.exchange:
        return
    modes = cavities(args.write)
    cases, terms = boxes(args.write)
    if args.write:
        save("box.csv", cases)
        save("reactions.csv", terms)
        save("cavity.csv", modes)
    print(f"Passed {len(cases)} box controls and {len(modes)} coaxial cavity calculations.")


if __name__ == "__main__":
    main()
