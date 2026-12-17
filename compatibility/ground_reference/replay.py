"""Replay the two UDel Python ports and NEC2DX on the author's generated decks."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from compatibility.fortran.driver import DX, execute
from experiments.check_reports import ports

HERE = Path(__file__).resolve().parent
PAGE = "dipoleHgtSweep.html"
WHEEL = "nec81-2.2.0-py3-none-any.whl"
PAGE_SHA = "4aa0d7a36a3e0e0e53ba3c9e25ab7e77bfe2fb874aa49912b23b7d3bc62ff036"
WHEEL_SHA = "bc708a163e5353d842376c15d7c2d7b3ed44f62c1a99e380671848d661ced37b"
NOV_SHA = "8f2480ab9129b8273e1f48810f01fff48f6ffd22c21a31b109d761e5439eaace"
GRID_SHA = "103d1c222f89d5fe2f39ab75f729669b69c68ba2a05c440c4064dfe2c3a3cdfc"


def checked(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"unexpected SHA-256 for {path}")
    return data


def verify_archive(root):
    """The November repository has two different trees. Pin the top-level package."""
    h = hashlib.sha256()
    for p in sorted((root / "nec81").rglob("*.py")):
        h.update(p.relative_to(root).as_posix().encode() + b"\0")
        h.update(hashlib.sha256(p.read_bytes()).digest())
    if h.hexdigest() != NOV_SHA:
        raise ValueError(f"unexpected November Python tree in {root}")


def published(page):
    """Extract both NEC-81 pairs of columns from the pinned table."""
    for row in re.findall(r"<tr>(.*?)</tr>", page, re.S):
        cells = re.findall(r"<td[^>]*>([^<]+)</td>", row.replace("&minus;", "-"))
        if cells:
            height = cells[0].split("&lambda;")[0]
            for i, gn in enumerate((0, 2)):
                z = complex(cells[1 + i].replace(" ", ""))
                yield height, gn, (z.real, z.imag, float(cells[4 + i].split()[0]))


def probe(work, mode, package, *args):
    # Separate processes avoid cross-job caches, same-name Python packages and stale fort.21.
    env = dict(
        os.environ,
        HOME=str(work),
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    with (work / (mode + ".log")).open("w") as log:
        subprocess.run(
            [sys.executable, "-I", "-B", HERE / "_probe.py", mode, package, *args],
            input=b"\n",
            stdout=log,
            stderr=subprocess.STDOUT,
            env=env,
            cwd=work,
            timeout=90,
            check=True,
        )
    return json.loads((work / (mode + ".json")).read_text())


def native(build, work, data):
    report = execute(build, work, DX, data)
    ((tag, segment, z),) = ports(report)
    if (tag, segment) != (1, 11) or (work / "case.nec").read_bytes() != data:
        raise ValueError("changed feed or deck")
    _, cut = report.split("RADIATION PATTERNS")
    rows = [s.split() for s in cut.splitlines() if re.match(r"^\s*\d+\.\d+\s+\d+\.", s)]
    if [(float(s[0]), float(s[1])) for s in rows] != [(i * 5, 0) for i in range(19)]:
        raise ValueError("unexpected NEC2DX cut")
    return z.real, z.imag, float(rows[0][4])


def display(values):
    return "%.1f %.1f %.2f" % tuple(values)


def triple(values):
    return " ".join(f"{x:.6f}" for x in values)


def replay(cache, pilot, build, output):
    grid = pilot / "nec81/heights/hf_02_g2/fort.21"
    checked(grid, GRID_SHA)
    checked(cache / WHEEL, WHEEL_SHA)
    verify_archive(cache / "nov")
    page = checked(cache / PAGE, PAGE_SHA).decode()
    for height, gn, target in published(page):
        name = f"hf_{round(float(height) * 100):02d}_g{gn}"
        work = output / name
        work.mkdir(parents=True)
        archived = probe(work, "nov", cache / "nov", height, str(gn))
        deck = (work / "case.nec").read_bytes()
        dx = native(build, work / "nec2dx", deck)
        wheel = probe(work, "wheel", cache / WHEEL)["values"]
        shared = probe(work, "grid", cache / WHEEL, grid)["values"] if gn == 2 else None
        nov = archived.pop("values")
        row = dict(
            case=name,
            height_m=deck.splitlines()[2].split()[5].decode(),
            input_sha256=hashlib.sha256(deck).hexdigest(),
            page=display(target),
            november=triple(nov),
            nec2dx=triple(dx),
            wheel=triple(wheel),
            wheel_sun4=triple(shared) if shared else "-",
            **archived,
        )
        for values in (nov, wheel, shared):
            if values is not None and display(values) != row["page"]:
                raise ValueError(f"{name} disagrees with published table. See {work}")
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cache", "pilot", "build", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rows = list(
        replay(args.cache.resolve(), args.pilot.resolve(), args.build, args.output.resolve())
    )
    path = args.output / "results.tsv"
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if args.check and path.read_bytes() != (HERE / "results.tsv").read_bytes():
        raise SystemExit(f"ground reference drift. Compare {path} with {HERE / 'results.tsv'}")
    print(f"Both Python ports matched the page on {len(rows)} decks. Wrote {path}")


if __name__ == "__main__":
    main()
