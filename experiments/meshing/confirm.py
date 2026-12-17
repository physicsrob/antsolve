"""Check the second frozen choices against local shifts and new counts."""

import argparse
from dataclasses import replace
from pathlib import Path

from .rebuild import rebuild
from .search import write_rows
from .selection import relative
from .steps import layouts
from .verify import difference, frozen


def placements(problem, x, k):
    counts = {
        name: tuple((3 * k * n) // 2 + 1 for n in legs) for name, legs in problem.counts.items()
    }
    recut = replace(problem, counts=counts)
    return dict(
        uniform=rebuild(problem, x, k, k),
        near=rebuild(problem, x, k, k, move="near"),
        far=rebuild(problem, x, k, k, move="far"),
        recut=rebuild(recut, x, 1, k),
        both=rebuild(recut, x, 1, (3 * k + 1) // 2),
    )


def joint(a, b):
    return max(
        relative(x, y)
        for x, y in zip(a.impedance_ohm + a.gain, b.impedance_ohm + b.gain, strict=True)
    )


def run(path):
    decisions = frozen("paths")
    reference = {
        (r["family"], r["geometry"], int(r["factor"]), float(r["hz"])): r
        for r in frozen("steps")
        if r["factor"] == r["parts"]
    }
    rows, summary, changes = [], [], {}
    largest = 0
    for case, label, x in layouts():
        hz = case.frequency_hz if isinstance(case.frequency_hz, tuple) else (case.frequency_hz,)
        for k in range(1, 5):
            key = case.name, label, k
            configurations = placements(case, x, k)
            for name, result in configurations.items():
                for f, z, w, g in zip(
                    hz, result.impedance_ohm, result.accepted_power_w, result.gain, strict=True
                ):
                    if name == "uniform":
                        diff = difference(reference[(*key, f)], z, w, g)
                        if diff > 1e-7:
                            raise ArithmeticError(
                                f"Reconstruction mismatch on {key} at {f} Hz ({diff})"
                            )
                        largest = max(diff, largest)
                    rows.append(
                        dict(
                            family=case.name,
                            geometry=label,
                            candidate=k,
                            configuration=name,
                            hz=f,
                            resistance_ohm=z.real,
                            reactance_ohm=z.imag,
                            accepted_w=w,
                            gain=g,
                        )
                    )
            base = configurations.pop("uniform")
            changes[key] = {name: joint(base, value) for name, value in configurations.items()}
            changes[key]["drive"] = joint(configurations["recut"], configurations["both"])

    print(f"Largest uniform reconstruction difference {largest:.6g}")
    for choice in decisions:
        check = changes[choice["family"], choice["geometry"], int(choice["factor"])]
        worst = max(check.values())
        keys = ("family", "geometry", "rule", "target", "factor", "met", "solves", "largest")
        summary.append(
            dict(
                **{key: choice[key] for key in keys},
                **check,
                worst=worst,
                passed=int(worst <= float(choice["target"])),
            )
        )
    write_rows(path / "placements.csv", rows)
    write_rows(path / "confirmed.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing empty output directory")
    run(parser.parse_args().directory)
