"""Apply the original limits and refinement rule to the saved surface calculations."""

from argparse import ArgumentParser
import csv
from io import StringIO
from pathlib import Path

from ...physics.offset.compare import compare, observations

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parents[1] / "physics/offset_tube/results.csv"


def audit(path):
    with path.open(newline="") as file:
        rows = {row["case"]: row for row in csv.DictReader(file)}
    for label in ("prediction", "axial", "polygon", "across", "rim", "fd_200um", "fd_100um"):
        expected = int(label not in ("prediction", "fd_200um"))
        if label not in rows or int(rows[label]["last"]) != expected:
            raise ValueError(f"missing comparison row or incorrect refinement flag for {label}")
    for row in rows.values():
        loss = float(row["radiated_W"]) / float(row["feed_W"]) - 1
        if not abs(loss) < 0.001:
            raise ValueError(f"check power in {row['case']}")
    target = observations(path)
    reference = observations(REFERENCE)
    # The earlier protocol called the candidate 'line'. Here that role
    # belongs to the full surface calculation in Antsolve.
    return [
        {
            k.replace("line", "default"): round(v, 8) if isinstance(v, float) else v
            for k, v in r.items()
        }
        for r in compare(target, reference)
    ]


def report(path=HERE / "results.csv"):
    rows = audit(path)
    result = StringIO()
    writer = csv.DictWriter(result, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return result.getvalue()


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("results", nargs="?", type=Path, default=HERE / "results.csv")
    args = p.parse_args()
    result = report(args.results)
    print(result, end="")
    if args.results == HERE / "results.csv" and result != (HERE / "comparison.csv").read_text():
        raise AssertionError("recheck the saved implementation comparison")


if __name__ == "__main__":
    main()
