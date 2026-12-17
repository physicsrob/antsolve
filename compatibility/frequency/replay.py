"""Hold the saved Torch report fixed and vary only the NEC2DX input frequency."""

import argparse
import cmath
import csv
import math
from pathlib import Path

from compatibility.fortran.build import sha
from compatibility.fortran.driver import DX, execute
from compatibility.fortran.pilot import listing_hash
from compatibility.reports import read_report
from . import CASES, HERE, source, trials


def extract(text):
    report = read_report(text)
    (feed,) = [t for t in report.tables if t.kind == "feed"]
    (row,) = feed.rows
    (pattern,) = [t for t in report.tables if t.kind == "RP"]
    phases = [t.rows[0][2] for t in report.tables if t.kind == "range"]
    field = [cmath.rect(r[i], math.radians(r[i + 1])) for r in pattern.rows for i in (8, 10)]
    identity = (row[:4], tuple(r[:2] for r in pattern.rows), len(phases))
    return identity, complex(*row[6:8]), field, phases[0] if phases else ""


def rows(build, paired, output):
    for name in CASES:
        group, family, original = source(name)
        pair = paired / group / DX.solver / family / name
        with (paired / group / "comparison.csv").open() as stream:
            (prior,) = [
                r
                for r in csv.DictReader(stream)
                if (r["profile"], r["family"], r["name"]) == (DX.solver, family, name)
            ]
        candidate = (pair / "candidate.out").read_text("ascii")
        if (
            prior["backend"] != "torch"
            or prior["identity"] != "matched"
            or (pair / "case.nec").read_bytes() != original
            or prior["input_sha256"] != sha(original)
            or prior["candidate_untimed_sha256"] != listing_hash(candidate)
        ):
            raise ValueError(f"unexpected original pair for {name}")
        c_id, c_z, c_field, c_phase = extract(candidate)
        c_norm_sq = math.fsum(abs(x) ** 2 for x in c_field)
        for trial, mhz, deck in trials(original):
            native = execute(build, output / name / trial, DX, deck)
            n_id, n_z, n_field, n_phase = extract(native)
            if trial == "original":
                original_mhz = mhz
                if prior["reference_untimed_sha256"] != listing_hash(native):
                    raise ValueError(f"original native replay differed for {name}")
            if c_id != n_id:
                raise ValueError(f"ports, drive or grid changed for {name}/{trial}")
            diff = math.fsum(abs(a - b) ** 2 for a, b in zip(c_field, n_field, strict=True))
            norm = math.fsum(abs(b) ** 2 for b in n_field)
            if trial == "original" and not (
                math.isclose(abs(c_z - n_z), float(prior["max_port_ohm"]), rel_tol=1e-10)
                and math.isclose(
                    math.sqrt(diff / norm), float(prior["RP_field_rel"]), rel_tol=1e-10
                )
            ):
                raise ValueError(f"original metrics differ from paired study for {name}")
            yield dict(
                name=name,
                trial=trial,
                torch_MHz=original_mhz,
                native_MHz=mhz,
                torch_R=c_z.real,
                torch_X=c_z.imag,
                native_R=n_z.real,
                native_X=n_z.imag,
                abs_dZ_ohm=f"{abs(c_z-n_z):.10g}",
                RP_field_rel=f"{math.sqrt(diff/norm):.10g}",
                RP_norm_ppm=f"{(math.sqrt(c_norm_sq/norm)-1)*1e6:.6f}",
                torch_range_deg=c_phase,
                native_range_deg=n_phase,
                torch_input_sha256=sha(original),
                native_input_sha256=sha(deck),
                torch_untimed_sha256=prior["candidate_untimed_sha256"],
                native_untimed_sha256=listing_hash(native),
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--paired", type=Path, required=True, help="parent of study/ and public/")
    parser.add_argument("--output", type=Path, required=True, help="fresh output directory")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    manifest = (args.build / "build.json").read_bytes()
    if manifest != (HERE.parent / "fortran/build.json").read_bytes():
        raise ValueError("expected the recorded NEC2DX build")
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "build.json").write_bytes(manifest)
    data = list(rows(args.build, args.paired, args.output))
    path = args.output / "results.tsv"
    with path.open("w", encoding="ascii", newline="") as stream:
        writer = csv.DictWriter(stream, list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
    if args.check and path.read_bytes() != (HERE / path.name).read_bytes():
        raise SystemExit(f"frequency controls changed, inspect {path}")
    print(
        f"Recorded {len(data)} native runs on {len(CASES)} jobs. Changed inputs are diagnostics only."
    )


if __name__ == "__main__":
    main()
