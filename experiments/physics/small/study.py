"""Reproduce low-frequency controls from the repository root."""

import argparse
import csv
from math import inf, nextafter
from pathlib import Path

from .identity import check_identity
from .loops import F0, R0, loaded, maxwell, mutual, tune
from .square import probe
from .static import electrostatic

UNEVEN = (11, 15, 19, 23)
LOW = 749.5


def coupled(full, static):
    cases = [
        (side, cuts, 16, hz)
        for side in (1.0, 0.1)
        for cuts in (8, 16, 32, UNEVEN)
        for hz in (749500.0, 74950.0, 7495.0, LOW)
    ]
    if full:
        cases += [
            (side, 32, 16, hz) for side in (1.0, 0.1) for hz in (nextafter(LOW, inf), 74.95, 0.7495)
        ]
        cases += [(side, 32, arm, LOW) for side in (1.0, 0.1) for arm in (8, 32, 64)]
    else:
        cases = [(0.1, 32, 16, hz) for hz in (749500.0, 7495.0, LOW)] + [(1.0, UNEVEN, 16, LOW)]
    rows = [probe(*case) for case in cases]
    for r in rows:
        assert r["pin"] > 0 and abs(r["power"]) < 1e-7
        assert r["new_cond"] < 2e4
        if r["hz"] <= LOW:
            assert abs(r["L_rel"]) < 5e-8
        if r["hz"] == 749500.0:
            assert abs(r["new"] / r["old"] - 1) < 2e-5
    for side, cuts, arm, hz in cases:
        if hz < 7495 and arm == 16 and (side, cuts, arm, 7495.0) in cases:
            high = rows[cases.index((side, cuts, arm, 7495.0))]
            low = rows[cases.index((side, cuts, arm, hz))]
            assert abs(low["new"] / high["new"] - 1) < 1e-6
    for side in (1.0, 0.1):
        model = next(
            r
            for r in rows
            if r["side"] == side and r["hz"] == LOW and r["arm"] == (64 if full else 16)
        )
        ref = next(r for r in reversed(static) if r["side"] == side)
        assert abs(model["new"].imag * 1e12 / ref["imag_pA_Hz"] - 1) < 0.005
    return rows


def _readable(row):
    out = {k: v for k, v in row.items() if not isinstance(v, complex)}
    out["cuts"] = str(row["cuts"]).replace(", ", "/").strip("()")
    for k in ("old", "old_stable", "new", "volts", "dip", "full", "local_dip", "local_full"):
        label, x = (
            (k + "_pA_Hz", row[k] * 1e12)
            if k in ("old", "old_stable", "new")
            else (k + "_V", row[k])
        )
        out[label + "_real"] = x.real
        out[label + "_imag"] = x.imag
    for k in ("dip", "full", "local_dip", "local_full"):
        out[k + "_rel"] = abs(row[k] / row["volts"])
    return out


def coaxial(full):
    # Refine polygon, straight-edge sampling, radius and frequency separately.
    common = (0.001, 29980.0)
    cases = [(32, 1, *common)]
    if full:
        cases = [(n, 1, *common) for n in (16, 32, 64, 128)]
        cases += [(32, 2, *common), (64, 1, 0.0005, 29980.0), (64, 1, 0.001, 299800.0)]
    data = [mutual(*c, ad=c[0] <= 64 and c[1] == 1 and c[2:] == common) for c in cases]
    for r in data:
        assert abs(r["reciprocity"]) < 1e-10 and abs(r["fd_rel"]) < 1e-6
        if r["ad_rel"] is not None:
            assert abs(r["ad_rel"]) < 1e-7
        if r["sides"] >= 32:
            assert abs(r["M_rel"]) < 0.01 and abs(r["slope_rel"]) < 0.01
    if full:
        _, base, medium, fine, split, thin, fast = data
        for label, ref in zip(("M_H", "slope_H_m"), maxwell()):
            assert abs(fine[label] / medium[label] - 1) < 0.005
            assert abs(split[label] / base[label] - 1) < 0.005
            limit = fine[label] + (fine[label] - medium[label]) / 3
            limit += (thin[label] - medium[label]) * 4 / 3 + (medium[label] - fast[label]) / 99
            assert abs(limit / ref - 1) < 1e-4
            print(f"Extrapolated {label} {limit:.10g} against {ref:.10g}")
    return data


def check(full):
    static = [
        electrostatic(side, n, n, 2)
        for side in (1.0, 0.1)
        for n in ((16, 32, 64, 128) if full else (64,))
    ]
    squares = coupled(full, static)
    mutuals = coaxial(full)
    cap = loaded(F0, R0)
    tuning = [tune(ratio, cap) for ratio in ((0.99, 1.0, 1.01) if full else (1.0,))]
    for row in tuning:
        assert row["R_ohm"] > 0 and row["radiation_W"] > 0 and row["load_W"] > 0
        assert abs(row["balance"]) < 0.001 and abs(row["radiation_rel"]) < 1e-6
        assert row["law_ohm"] < 1e-10
        assert max(row[k] for k in ("f_ad_rel", "r_ad_rel", "f_fd_rel", "r_fd_rel")) < 2e-5
    assert abs(tuning[len(tuning) // 2]["X_ohm"]) < 1e-10
    if full:
        assert tuning[0]["X_ohm"] < 0 < tuning[-1]["X_ohm"]
    cycles = [check_identity(hz) for hz in (LOW, 749500.0, 29980000.0)]
    for r in cycles:
        assert max(r["error"], r["slope"]) < 2e-14
        assert r["du"] > 0.01 and r["fd_error"] < 1e-8
    return dict(
        identity=cycles,
        square=list(map(_readable, squares)),
        static=static,
        mutual=mutuals,
        tuning=tuning,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--check", action="store_true", help="run the focused controls")
    actions.add_argument("--write", action="store_true", help="check the full grid and write CSVs")
    args = parser.parse_args()
    data = check(args.write)
    for name, rows in data.items():
        print(f"{name} passed {len(rows)} cases")
        if args.write:
            with Path(__file__).with_name(name + ".csv").open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


if __name__ == "__main__":
    main()
