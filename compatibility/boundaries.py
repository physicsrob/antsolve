"""Tiny diagnostic jobs for disputed topology, load and report parser behavior."""

import argparse
from pathlib import Path

from experiments.check_reports import ports
from .cases import Case
from .fortran.driver import DX
from .study import measure, write_table

DIPOLE = "GW 1 21 0. 0. -.25 0. 0. .25 .001"
FREQ = "FR 0 1 0 0 299.792458"


def examples():
    def example(name, wires=DIPOLE, terminal=11, loads="", comments=""):
        text = f"{comments}CE\n{wires}\nGE 0\n{FREQ}\nEX 0 1 {terminal} 0 1.\n{loads}XQ\nEN\n"
        return Case("boundary", name, text.encode("ascii"))

    yield example(
        "gap",
        "GW 1 10 0. 0. -.25 0. 0. -.00001 .00001\n" "GW 2 10 0. 0. .00001 0. 0. .25 .00001",
        10,
    )
    # Same two wires rotated by 45 degrees, rounded well away from the threshold.
    yield example(
        "rotated",
        "GW 1 10 -.1767766953 0. -.1767766953 -.0000070711 0. -.0000070711 .00001\n"
        "GW 2 10 .0000070711 0. .0000070711 .1767766953 0. .1767766953 .00001",
        10,
    )
    tap = "GW 2 5 0. 0. 0. .25 0. 0. .001"
    yield example("tap", "GW 1 10 0. 0. -.25 0. 0. .25 .001\n" + tap, 10)
    yield example(
        "split-tap",
        "GW 1 5 0. 0. -.25 0. 0. 0. .001\n" "GW 1 5 0. 0. 0. 0. 0. .25 .001\n" + tap,
        10,
    )
    yield example("global", loads="LD 0 0 0 0 1.\n")
    yield example("overlap", loads="LD 0 1 11 11 5.\nLD 0 1 11 11 3.\n")
    yield example("empty-first", loads="LD 0 1 11 11 0.\nLD 0 1 11 11 3.\n")
    yield example("tiny-c", loads="LD 0 1 11 11 10. 0. 1.E-21\n")
    yield example("no-c", loads="LD 0 1 11 11 10. 0. 0.\n")
    yield example(
        "comments",
        comments="CM FREQUENCY= 300 MHZ\nCM --- RADIATION PATTERNS ---\n"
        "CM           NUMERICAL ELECTROMAGNETICS CODE (other)\n",
    )


def replay(build, output):
    output.mkdir(parents=True, exist_ok=False)
    rows = []
    for case in examples():
        row = measure(build, output, DX, case, "torch")
        path = output / DX.solver / case.family / case.name
        if row["reference"] != "completed":
            raise ValueError(f"reference did not complete {case.name}: {row}")
        for prefix, file in (("reference", "case.out"), ("candidate", "candidate.out")):
            if row[prefix] == "completed":
                report = (path / file).read_text("ascii")
                ((tag, segment, value),) = ports(report)
                row[prefix + "_tag"] = tag
                row[prefix + "_segment"] = segment
                row[prefix + "_R"] = value.real
                row[prefix + "_X"] = value.imag
                row[prefix + "_double_warning"] = "LOADED TWICE" in report
        rows.append(row)
        print(case.name, row["reference_R"], row["reference_X"], row["candidate"], row["identity"])
    write_table(rows, output / "comparison.csv")
    if any(r["candidate"] == "error" or r["identity"] == "different" for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    replay(arguments.build, arguments.out)
