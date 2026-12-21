"""Generate the guided-mode reference and spatial power controls."""

import argparse
import csv
from pathlib import Path

from .check import replay
from .collocation import MATERIALS, Pair
from .power import power


def write(path, records):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def run(directory):
    directory.mkdir(parents=True, exist_ok=True)
    results, refinement, powers = [], [], []
    for label, count, factor in (
        ("coarse", 8, 0.50),
        ("medium", 14, 0.50),
        ("fine", 20, 0.50),
        ("moved", 20, 0.43),
    ):
        pairs = {case: Pair(count, factor, eps) for case, eps in MATERIALS.items()}
        solutions = {case: pairs[case].roots() for case in ("equal", "unequal")}
        start = solutions["unequal"]["differential"].p
        lossy_mode = pairs["lossy"].lossy(start)
        solutions["lossy"] = {"differential": lossy_mode}
        if label == "fine":
            for order, lengths in ((10, 10), (16, 14), (24, 16), (32, 20)):
                powers.append(power(pairs["lossy"], lossy_mode, order, lengths))
        for case, modes in solutions.items():
            pair = pairs[case]
            for name, mode in modes.items():
                info = pair.diagnostics(mode)
                p, ratio = info.pop("p"), info.pop("ratio")
                row = dict(
                    case=case,
                    mode=name,
                    p_re=p.real,
                    p_im=p.imag,
                    ratio_re=ratio.real,
                    ratio_im=ratio.imag,
                    level=label,
                    count=count,
                    factor=factor,
                    **info,
                )
                (results if label == "fine" else refinement).append(row)

    write(directory / "results.csv", results)
    write(directory / "refinement.csv", refinement)
    write(directory / "power.csv", powers)
    replay(directory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    run(parser.parse_args().directory)
