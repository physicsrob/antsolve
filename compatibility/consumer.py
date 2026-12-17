"""Read paired files with the unmodified plot-antenna 2.4 parser, without plotting.

Only evaluate information this application retains. Audit its output against the
actual text of each listing as well as against the output for the other file.
"""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import os
from pathlib import Path
import sys

from .reports import read_report

FILENAME = "plot_antenna-2.4-py3-none-any.whl"
WHEEL_SHA256 = "987d8cbebdbe2aee73eddecc811e6d8a488bff757e14076b5e2ee3ef715dbff0"


def parser(wheel):
    if sha256(wheel.read_bytes()).hexdigest() != WHEEL_SHA256:
        raise ValueError("expected the unmodified plot-antenna 2.4 wheel")
    if not __debug__:
        raise RuntimeError("the external reader uses assertions, run without -O")
    os.environ["MPLBACKEND"] = "Agg"
    os.environ.setdefault("MPLCONFIGDIR", str(wheel.resolve().parent / "mpl"))
    sys.path.insert(0, str(wheel.resolve()))
    from plot_antenna import plot_antenna as api

    if wheel.resolve() not in Path(api.__file__).parents:
        raise RuntimeError("unexpected installed parser")
    cmd = api.options_general()
    api.options_gain(cmd)
    api.options_geo(cmd)
    api.options_swr(cmd)
    cmd.add_argument("filename")

    def read(path):
        obj = api.Gain_Plot(api.process_args(cmd, [str(path)]), {})
        obj.read_file(str(path))
        return (
            {k: v.impedance for k, v in obj.idata.items()},
            {k[0]: v.pattern for k, v in obj.gdata.items() if k[1] == "sum"},
            [tuple(row) for row in obj.segments],
        )

    return read


def projection(report):
    """First input row per solution and last solution or pattern at a frequency."""
    impedances, gains, segments = {}, {}, []
    nfeeds = npatterns = 0
    for t in report.tables:
        if t.kind == "feed":
            nfeeds += len(t.rows)
            impedances[t.frequency_mhz] = complex(*t.rows[0][6:8])
        elif t.kind == "RP":
            npatterns += 1
            gains[t.frequency_mhz] = {(r[0], r[1]): r[4] for r in t.rows}
        elif t.kind == "segment":
            segments.extend(row[1:4] for row in t.rows)
    gains = {f: g for f, g in gains.items() if len(g) > 1}
    return (impedances, gains, segments), nfeeds - len(impedances), npatterns - len(gains)


def probe(path, read):
    expected, omitted_feeds, omitted_patterns = projection(read_report(path.read_text("ascii")))
    try:
        observed = read(path)
    except (Exception, SystemExit) as e:
        return ("reader_error:" + type(e).__name__), None, omitted_feeds, omitted_patterns
    for label, a, b in zip(("Z", "gain", "geometry"), observed, expected, strict=True):
        if a != b:
            return "different_" + label, observed, omitted_feeds, omitted_patterns
    return "recovered", observed, omitted_feeds, omitted_patterns


def study(directory, read):
    with (directory / "comparison.csv").open() as f:
        cases = [r for r in csv.DictReader(f) if r["candidate"] == "completed"]
    if not cases:
        raise ValueError("no paired reports")
    for case in cases:
        row = {k: case[k] for k in ("profile", "family", "name")}
        folder = directory / case["profile"] / case["family"] / case["name"]
        ref, a, skipped_z, skipped_rp = probe(folder / "case.out", read)
        got, b, _, _ = probe(folder / "candidate.out", read)
        row.update(
            reference=ref,
            candidate=got,
            omitted_feeds=skipped_z,
            omitted_patterns=skipped_rp,
            comparable=False,
        )
        if ref == got == "recovered":
            za, ga, sa = a
            zb, gb, sb = b
            if (
                list(za) == list(zb)
                and list(ga) == list(gb)
                and all(list(ga[f]) == list(gb[f]) for f in ga)
                and len(sa) == len(sb)
            ):
                row.update(
                    comparable=True,
                    frequencies=len(za),
                    segments=len(sa),
                    directions=sum(map(len, ga.values())),
                    max_port_ohm=max(abs(za[f] - zb[f]) for f in za),
                    max_gain_db=max(
                        (abs(ga[f][xy] - gb[f][xy]) for f in ga for xy in ga[f]), default=""
                    ),
                )
        yield row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path, help="raw output of compatibility.study")
    ap.add_argument("--wheel", type=Path, default=Path(".build/readers") / FILENAME)
    args = ap.parse_args()
    rows = list(study(args.directory, parser(args.wheel)))
    with (args.directory / "reader.csv").open("w", newline="") as f:
        writer = csv.DictWriter(
            f, list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    for labels, n in Counter(
        (r["reference"], r["candidate"], r["comparable"]) for r in rows
    ).items():
        print(n, *labels)
    if any(r["reference"] == "recovered" and not r["comparable"] for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
