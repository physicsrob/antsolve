"""Cross-check fixed records by executing GNU Fortran formatted I/O in isolation."""

import argparse
import csv
import re
from pathlib import Path

import numpy as np

from .deck import fields, parse
from .fortran_runtime import Runtime
from .listing import current_row, lines, polarizations, solve_deck
from .models import RESULTS
from .text_io import paths

EXTRA = ("TL", "NT", "XQ", "PQ", "NE")


def cards(runtime):
    # Include both directions of the format mismatch experiment. Never pass
    # a decoded record to a solver in this part of the study.
    for family, name, style, path in paths():
        totals = {}
        for group in ("geometry", "control"):
            counts = dict(identical=0, different=0, rejected=0)
            for line in path.read_text().splitlines():
                key = line[:2]
                if key in ("CM", "CE") or (group == "geometry") != (key in ("GW", "GE")):
                    continue
                target, i, f = fields(line, style, EXTRA)
                try:
                    got = runtime.read[group](line.encode("ascii"))
                except ValueError:
                    counts["rejected"] += 1
                    continue
                counts["identical" if got == (target.encode(), *i, *f) else "different"] += 1
            totals.update({f"{group}_{k}": n for k, n in counts.items()})
        yield dict(family=family, name=name, style=style, **totals)


def source_rows(r):
    # Raw numerical values, before any print rounding. No field or current
    # computation in the Fortran runtime and no reversal of printed values.
    tags = [w.tag for w in r.job.wires for _ in range(w.n)]
    for (_, _, v), k in zip(r.job.sources, r.feeds, strict=True):
        i = r.current[k]
        z = v / i
        a = [x for p in (v, i, z, 1 / z) for x in (p.real, p.imag)]
        yield "feed", (tags[k], k + 1, *a, (v * i.conjugate()).real / 2)
    for k, i in enumerate(r.current):
        yield (
            "wire",
            (
                k + 1,
                tags[k],
                *r.geometry.center[k],
                r.geometry.length[k],
                i.real,
                i.imag,
                abs(i),
                np.angle(i, deg=True),
            ),
        )
    major, minor, total, axial, tilt, sense = polarizations(r.et, r.ep, r.pin)
    etm, etp = abs(r.et), np.angle(r.et, deg=True)
    epm, epp = abs(r.ep), np.angle(r.ep, deg=True)
    for j in range(r.et.shape[1]):
        for i in range(r.et.shape[0]):
            idx = (i, j)
            yield (
                "pattern",
                (
                    3 * i,
                    6 * j,
                    major[idx],
                    minor[idx],
                    total[idx],
                    axial[idx],
                    tilt[idx],
                    sense[idx].ljust(6).encode("ascii"),
                    etm[idx],
                    etp[idx],
                    epm[idx],
                    epp[idx],
                ),
            )


def compare(runtime, result):
    stats = {"wire_gnu": 0}
    for group in ("feed", "wire", "pattern"):
        for item in ("rows", "identical", "numeric"):
            stats[f"{group}_{item}"] = 0
    printed = (line.encode("ascii") for line in lines(result) if re.match(r"^\s*\d", line))
    for raw, (group, values) in zip(printed, source_rows(result), strict=True):
        actual = runtime.read[group](raw)
        expected = runtime.write[group](values)
        stats[group + "_rows"] += 1
        if group == "wire":
            k, tag = values[:2]
            g = result.geometry
            alternate = current_row(
                k, tag, g.center[k - 1], g.length[k - 1], result.current[k - 1], leading_zero=True
            )
            stats["wire_gnu"] += alternate.encode("ascii") == expected
        if raw == expected:
            stats[group + "_identical"] += 1
            stats[group + "_numeric"] += 1
        else:
            other = runtime.read[group](expected)
            stats[group + "_numeric"] += actual == other

    return stats


def reports(runtime):
    for family, name, style, path in paths():
        if family not in ("core", "nbs"):
            continue
        deck = path.read_text()
        if parse(deck, style).ground == 2:
            continue
        result = solve_deck(deck, style)
        yield dict(family=family, name=name, style=style, **compare(runtime, result))


def run(out):
    runtime = Runtime()
    for key, fn in (("fortran_cards", cards), ("fortran_rows", reports)):
        with (out / (key + ".csv")).open("w", newline="") as f:
            count = 0
            for row in fn(runtime):
                if not count:
                    writer = csv.DictWriter(f, fieldnames=row.keys())
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
                count += 1
            print(key, count, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
