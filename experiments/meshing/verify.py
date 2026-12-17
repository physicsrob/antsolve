"""Challenge the frozen choices on additional cuts. Never use a replay to reselect."""

import argparse
import csv
import hashlib
from pathlib import Path

from .rebuild import rebuild
from .search import cases, write_rows
from .selection import relative

EVIDENCE = Path(__file__).parent / "evidence"
HASHES = {
    # Frozen at 201e498 before the first replay.
    "choices": "19d94b0453e62780a880a04154b2e4290b2b5b411daf2cf70b46d49f47817b40",
    "search": "386697d17105f76b10be777fbad83928dd457c000bfbd4d9ff3688fd1528b96a",
    # Frozen at b32cef3 before the additional placement checks.
    "steps": "95a9920bc07a0a41e11adf1e8aee0340c9fd66dbb542fd22762f238b068ce79b",
    "paths": "a720963f92907e291dd535fb49501841a32a2904169572ba76348317f00dec2a",
}


def frozen(name):
    data = (EVIDENCE / f"{name}.csv").read_bytes()
    if hashlib.sha256(data).hexdigest() != HASHES[name]:
        raise ValueError(f"expected the frozen {name}.csv")
    return list(csv.DictReader(data.decode("ascii").splitlines()))


def difference(base, z, w, gain):
    reference = complex(float(base["resistance_ohm"]), float(base["reactance_ohm"]))
    return max(
        relative(z, reference),
        relative(w, float(base["accepted_w"])),
        relative(gain, float(base["gain"])),
    )


def challenges(k):
    return dict(uniform=(k, k), shift=(k, k), ordinary=(k + 2, k), drive=(k, k + 2), finer=(6, 6))


def replay(search, layouts=cases):
    """Rebuild all four candidates. The common (6,6) solve is shared within a layout."""
    reference = {
        (r["family"], r["geometry"], int(r["factor"]), float(r["hz"])): r
        for r in search
        if r["factor"] == r["parts"]
    }
    rows = []
    largest = 0.0
    for case, label, x in layouts():
        hz = case.frequency_hz if isinstance(case.frequency_hz, tuple) else (case.frequency_hz,)
        cache = {}
        for k in range(1, 5):
            for name, (m, p) in challenges(k).items():
                shifted = name == "shift"
                key = m, p, shifted
                if key not in cache:
                    cache[key] = rebuild(case, x, m, p, shifted=shifted)
                values = cache[key]
                for f, z, w, gain in zip(
                    hz, values.impedance_ohm, values.accepted_power_w, values.gain, strict=True
                ):
                    if name == "uniform":
                        base = reference[case.name, label, k, f]
                        diff = difference(base, z, w, gain)
                        if diff > 1e-7:
                            raise ArithmeticError(
                                f"Uniform replay mismatch on {case.name} {label} k={k}, {f} Hz ({diff})"
                            )
                        largest = max(largest, diff)
                    rows.append(
                        dict(
                            family=case.name,
                            geometry=label,
                            candidate=k,
                            challenge=name,
                            factor=m,
                            parts=p,
                            hz=f,
                            resistance_ohm=z.real,
                            reactance_ohm=z.imag,
                            accepted_w=w,
                            gain=gain,
                        )
                    )
    print(f"Largest uniform reconstruction difference {largest:.6g}")
    return rows


def verify(choices, rows):
    samples = {}
    for r in rows:
        key = r["family"], r["geometry"], r["candidate"], r["challenge"]
        samples.setdefault(key, {})[r["hz"]] = (
            complex(r["resistance_ohm"], r["reactance_ohm"]),
            r["gain"],
        )

    def changes(family, label, k, joint):
        base = samples[family, label, k, "uniform"]
        result = {}
        for name in ("shift", "ordinary", "drive", "finer"):
            probe = samples[family, label, k, name]
            result[name] = max(
                relative(base[f][i], probe[f][i]) for f in base for i in range(2 if joint else 1)
            )
        return result

    for decision in choices:
        family, label = decision["family"], decision["geometry"]
        joint = decision["request"] == "joint"
        k, target = int(decision["factor"]), float(decision["target"])
        tested = changes(family, label, k, joint)
        worst = max(tested.values())
        possible = any(
            max(changes(family, label, m, joint).values()) <= target for m in range(1, 5)
        )
        transfer = ""
        if label == "start":
            transfer = max(changes(family, "selected", k, joint).values())
        keys = ("family", "geometry", "rule", "request", "target", "factor", "met", "solves")
        yield dict(
            **{key: decision[key] for key in keys},
            **tested,
            worst=worst,
            passed=int(worst <= target),
            any_factor=int(possible),
            transfer_max=transfer,
        )


def run(path, *, steps=False):
    if steps:
        # Post hoc comparison. Some of these cells are part of the doubling
        # schedule, so this is not an independent test of that rule.
        from .steps import layouts

        choices = [dict(r, request="joint") for r in frozen("paths")]
        rows = replay(frozen("steps"), layouts)
        prefix = "steps_"
    else:
        choices = frozen("choices")
        rows = replay(frozen("search"))
        prefix = ""
    write_rows(path / f"{prefix}replay.csv", rows)
    write_rows(path / f"{prefix}verification.csv", list(verify(choices, rows)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing empty output directory")
    parser.add_argument(
        "--steps", action="store_true", help="apply the first challenges to the second choices"
    )
    args = parser.parse_args()
    run(args.directory, steps=args.steps)
