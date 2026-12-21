"""Check the production angular assembly against independent prescribed-current evidence."""

import cmath
import csv
from pathlib import Path

from experiments.assembly.ground import replay as ground


def observations():
    data = {}
    with Path(__file__).with_name("observed.csv").open(newline="") as f:
        rows = csv.reader(f)
        next(rows)
        for medium, height, order, prop, evan, quantity, *items in rows:
            key = medium, int(height), int(order), quantity
            n = 4 if height == "12" else 1
            if (
                key in data
                or len(items) != 4
                or any(items[n:])
                or int(prop) <= 0
                or int(evan) < 0
                or int(prop) + int(evan) > 262144
            ):
                raise ValueError(key)
            data[key] = tuple(complex(item) for item in items[:n])
            if not all(map(cmath.isfinite, data[key])):
                raise ValueError(key)
    return data


def square():
    results = {}
    for name, case, rule in [("clearance", "3", "weak18"), ("lossy", None, "rays16")]:
        with ground.EVIDENCE.with_name(name + ".csv").open() as f:
            rows = csv.reader(f)
            next(rows)
            for label, method, z, d in rows:
                if method == rule and (case is None or case == label):
                    medium = "pec" if case else label
                    results[medium, "reflected"] = (complex(z),)
                    results[medium, "slope"] = (complex(d),)
    return results


def main():
    archive = ground.read()
    close = square()
    data = observations()
    print(
        "medium   mm        Z err   slope err     refine Z     refine h    min work W     balance"
    )
    for case in ("air", "pec", "soil", "sea"):
        limits = {"air": (0.0, 0.0), "pec": (1e-4, 1e-4)}.get(case, (0.005, 0.01))
        for height in (12, 3):
            if height == 3 and case == "air":
                continue
            error = []
            refine = []
            for (name, floor), limit in zip(
                (("reflected", 0.01), ("slope", 0.1)), limits, strict=True
            ):
                a = data.pop((case, height, 10, name))
                b = data.pop((case, height, 14, name))
                ref = archive[case, "spatial", name] if height == 12 else close[case, name]
                error.append(ground._error(a, ref, floor))
                refine.append(ground._error(a, b, floor))
                ground._limit(error[-1], limit, f"{case} {height} {name}")
                ground._limit(refine[-1], limit / 2, f"{case} {height} {name} refinement")
                if name == "reflected":
                    z = a
            row = f"{case:6} {height:4d} " + " ".join(f"{x:11.4g}" for x in error + refine)
            if height == 12:
                work = ground._work(archive["pec", "weak", "free"], z)
                outgoing = ground._sum(
                    *(archive[case, "spectrum", key] for key in ("sky", "prop", "evan"))
                )
                minimum = ground._minimum(work)
                balance, _ = ground.quotients(outgoing, work)
                ground._limit(-minimum, 1e-9, case + " passivity")
                ground._limit(balance, 0.001, case + " all-drive balance")
                row += f"  {minimum:12.5g}  {balance:10.4g}"
            print(row)
    if data:
        raise ValueError(f"Unexpected rows {list(data)}")


if __name__ == "__main__":
    main()
