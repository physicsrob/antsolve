"""Optional port checks for installed NEC executables or previously saved reports."""

import argparse
import csv
import hashlib
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from ..check_reports import ports
from .models import ROOT, corpus


def compare(name, m, report, style="models"):
    reading = list(ports(report))
    if len(reading) != len(m.sources):
        raise ValueError(f"Expected {len(m.sources)} input rows, found {len(reading)}")
    with open(ROOT / "benchmarks/checks.csv") as f:
        expected = {
            (int(r["tag"]), int(r["segment"])): complex(float(r["R_ohm"]), float(r["X_ohm"]))
            for r in csv.DictReader(f)
            if r["name"] == name and r["style"] == ("free" if style == "models" else style)
        }
    tags = np.repeat([w.tag for w in m.wires], [w.n for w in m.wires])
    actual = {}
    for tag, segment, z in reading:
        if (tag, segment) in actual:
            raise ValueError("Duplicate source")
        actual[tag, segment] = z
    ports_ = [(tag, 1 + np.flatnonzero(tags == tag)[s - 1]) for tag, s, _ in m.sources]
    zin = np.array([actual[k] for k in ports_])
    ref = np.array([expected[k] for k in ports_])
    if not np.isfinite(zin).all():
        raise ValueError("Non-finite result")
    return float(np.max(abs(zin / ref - 1)))


def command(engine, path):
    if engine == "nec81":
        return ["nec81", str(path), "case.out"], None
    if engine == "nec2dxs":
        return ["nec2dxs"], path.read_text()
    exe = [engine]
    if engine in ("onec", "onec-nec2c"):
        exe = ["onec", "-f", "original" if engine == "onec" else "nec2c"]
    return [*exe, "-i", str(path), "-o", "case.out"], None


def process(args):
    for name, m in corpus():
        if args.cases and name not in args.cases:
            continue
        try:
            if args.reports:
                output = (args.reports / (name + ".out")).read_text()
            else:
                path = ROOT / "benchmarks" / args.style / (name + ".nec")
                argv, stdin = command(args.engine, path)
                with tempfile.TemporaryDirectory() as d:
                    result = subprocess.run(
                        argv,
                        input=stdin,
                        cwd=d,
                        timeout=120,
                        capture_output=True,
                        text=True,
                    )
                    if result.returncode:
                        raise ValueError(f"exit {result.returncode}: {result.stderr[:140]}")
                    output = (
                        result.stdout if stdin is not None else (Path(d) / "case.out").read_text()
                    )
            err = compare(name, m, output, args.style)
            yield dict(
                name=name,
                status="ok" if err <= args.tolerance else "different",
                port_rel=err,
                detail="",
            )
        except (ValueError, KeyError, OSError, subprocess.TimeoutExpired) as exc:
            yield dict(name=name, status="error", port_rel="", detail=str(exc))


def main():
    ap = argparse.ArgumentParser()
    choices = ap.add_mutually_exclusive_group(required=True)
    choices.add_argument(
        "--engine", choices=["nec2c", "nec2++", "nec2dxs", "nec81", "onec", "onec-nec2c"]
    )
    choices.add_argument("--reports", type=Path)
    ap.add_argument("--style", choices=["models", "fixed"], default="models")
    ap.add_argument("--tolerance", type=float, default=1e-3)
    ap.add_argument("cases", nargs="*")
    args = ap.parse_args()
    if set(args.cases) - set(dict(corpus())):
        ap.error("Unknown model name")
    engine = args.engine or "reports"
    digest = ""
    if args.engine:
        exe = shutil.which("onec" if args.engine.startswith("onec") else args.engine)
        if exe is None:
            ap.error(f"Missing executable {args.engine}")
        digest = hashlib.sha256(Path(exe).read_bytes()).hexdigest()
    rows = [
        dict(engine=engine, binary_sha256=digest, style=args.style, tolerance=args.tolerance, **row)
        for row in process(args)
    ]
    folder = ROOT / ".build/external"
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / (engine + "-" + args.style + ".csv")
    with path.open("w") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print(path, f"{sum(r['status'] == 'ok' for r in rows)}/{len(rows)} within tolerance")
    return int(any(r["status"] != "ok" for r in rows))


if __name__ == "__main__":
    raise SystemExit(main())
