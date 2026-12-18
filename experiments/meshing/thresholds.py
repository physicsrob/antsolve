"""Replay joint decisions on the second study. The 2%, 3%, and 4% requests are exploratory."""

import argparse
import csv
from hashlib import sha256
from itertools import pairwise
from operator import itemgetter
from pathlib import Path

EVIDENCE = Path(__file__).parent / "evidence"
# The search was frozen at b32cef3, followed by the independent placements at f6706d4.
HASHES = {
    "steps": "95a9920bc07a0a41e11adf1e8aee0340c9fd66dbb542fd22762f238b068ce79b",
    "placements": "6acd82656907f3e64bdfd349da45a30e199800232986af4f4ba797a687771bee",
}


def read(name):
    data = (EVIDENCE / f"{name}.csv").read_bytes()
    if sha256(data).hexdigest() != HASHES[name]:
        raise ValueError(f"expected the frozen {name}.csv")
    layouts = {}
    for row in csv.DictReader(data.decode("ascii").splitlines()):
        layout = row["family"], row["geometry"]
        if name == "steps":
            mesh = int(row["factor"]), int(row["parts"])
        else:
            mesh = int(row["candidate"]), row["configuration"]
        sample = layouts.setdefault(layout, {}).setdefault(mesh, {})
        hz = float(row["hz"])
        sample[hz, "impedance"] = complex(float(row["resistance_ohm"]), float(row["reactance_ohm"]))
        sample[hz, "gain"] = float(row["gain"])
    return layouts


def worst(data, probes):
    """Keep the exact comparison that set the maximum over the requested samples."""

    def changes():
        for name, left, right in probes:
            for (hz, quantity), a in data[left].items():
                b = data[right][hz, quantity]
                scale = max(abs(a), abs(b))
                yield (abs(a - b) / scale if scale else 0.0), name, quantity, hz

    return max(changes(), key=itemgetter(0))


def choose(data, path, target):
    checked = {}
    for k, n in pairwise(path):
        checked[k] = worst(
            data,
            (
                ("ordinary", (k, k), (n, k)),
                ("drive", (k, k), (k, n)),
                ("both", (k, k), (n, n)),
            ),
        )
        if checked[k][0] <= target:
            break
    k = min(checked, key=lambda i: checked[i][0])
    return k, checked[k], 1 + 3 * len(checked)


def replay():
    search, placements = read("steps"), read("placements")
    for layout, trials in search.items():
        for rule, path in (("increment", (1, 2, 3, 4, 5)), ("double", (1, 2, 4, 8))):
            for percent in range(1, 6):
                target = percent / 100
                k, result, solves = choose(trials, path, target)
                # No placement measurement enters the search or its tie breaking.
                probes = [
                    (name, (k, "uniform"), (k, name)) for name in ("near", "far", "recut", "both")
                ]
                probes.append(("drive", (k, "recut"), (k, "both")))
                extra = worst(placements[layout], probes)
                yield dict(
                    family=layout[0],
                    geometry=layout[1],
                    rule=rule,
                    target=target,
                    basis="registered" if percent in (1, 5) else "exploratory",
                    factor=k,
                    solves=solves,
                    met=int(result[0] <= target),
                    search_worst=result[0],
                    search_probe=result[1],
                    search_quantity=result[2],
                    search_hz=result[3],
                    passed=int(extra[0] <= target),
                    extra_worst=extra[0],
                    extra_probe=extra[1],
                    extra_quantity=extra[2],
                    extra_hz=extra[3],
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing output directory")
    directory = parser.parse_args().directory
    rows = list(replay())
    with (directory / "thresholds.csv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
