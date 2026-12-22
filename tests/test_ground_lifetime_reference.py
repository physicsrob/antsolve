"""Optional GN 2 table lifetime probes against the two pinned GNU builds."""

import argparse
import json
from pathlib import Path
import re
import tempfile

from compatibility.fortran import driver
from compatibility.fortran.build import digest
from compatibility.reports import compare_reports, read_report
from antsolve import Unsupported, parse_program, read_grid
from antsolve.compat import simulate

# Identical fixed-width bytes are also whitespace-delimited for NEC2DX.
_HEADER = """CE
GW  1    7     -7.25        0.        3.      7.25        0.        3.       .01
GE  1
EX  0    1    4    0        1."""
_CARDS = {
    "ten": "FR  0    1    0    0       10.",
    "fresh": "FR  0    1    0    0     10.01",
    "twelve": "FR  0    1    0    0       12.",
    "narrow": "FR  0    2    0    0       10.       .01",
    "wide": "FR  0    2    0    0       10.       .02",
    "drift": "FR  0    3    0    0       10.       .01",
    "wider": "FR  0    2    0    0       10.       .03",
    "octave": "FR  1    2    0    0       10.        2.",
    "soil": "GN  2    0    0    0       13.      .005",
    "near": "GN  2    0    0    0     13.01      .005",
    "far": "GN  2    0    0    0     13.02      .005",
    "lossless": "GN  2    0    0    0        5.        0.",
    "limit": "GN  2    0    0    0      125.        0.",
    "neg": "GN  2    0    0    0        7.       -3.",
    "perfect": "GN  1",
    "XQ": "XQ",
    "NX": "NX\n" + _HEADER,
}
_SOIL = (13.0, 0.005, 10.0)
_NEG = (7.0, -3.0, 0.0)

# Each row fixes the native grid independently of the backend. The last
# column counts native feeds before a mismatch, or None for a full run.
_CASES = (
    ("narrow", _SOIL, "narrow soil XQ", None),
    ("fresh", (13.0, 0.005, 10.01), "fresh soil XQ", None),
    ("wide", _SOIL, "wide soil XQ", 1),
    ("drift", _SOIL, "drift soil XQ", 2),
    ("soil_inside", _SOIL, "ten soil XQ near XQ", None),
    ("soil_outside", _SOIL, "ten soil XQ far XQ", 1),
    ("intervening_ground", _SOIL, "ten soil XQ perfect XQ far XQ", 2),
    ("nx_inside", _SOIL, "ten soil XQ NX ten near XQ", None),
    ("nx_outside", _SOIL, "ten soil XQ NX ten far XQ", 1),
    ("first_use", _SOIL, "twelve perfect XQ NX ten soil XQ", None),
    ("zero_sigma", (5.0, 0.0, 10.0), "octave lossless XQ", None),
    ("neg_first_setup", _NEG, "twelve neg ten XQ", None),
    ("neg_narrow", _NEG, "neg wide XQ", None),
    ("neg_wide", _NEG, "neg wider XQ", 1),
    ("neg_retained", _NEG, "ten neg XQ twelve XQ", 1),
    ("neg_reissued", _NEG, "ten neg XQ twelve neg XQ", None),
    ("neg_nx", _NEG, "ten neg XQ NX twelve neg XQ", None),
    ("midpoint", (13.0, 0.005, 10.01), "wide soil XQ", None),
    ("just_inside", (125.124, 0.0, 10.0), "ten limit XQ", None),
    ("exact_limit", (125.125, 0.0, 10.0), "ten limit XQ", 0),
)


def native(build, fixed, work, data, grid):
    folder = "printed" if fixed else "reference"
    pins = (
        Path(__file__).resolve().parents[1] / "compatibility" / ("printed" if fixed else "fortran")
    )
    hashes = json.loads((pins / "build.json").read_text())["executables"]
    solver, generator = ("nec", "somnec") if fixed else ("nec2dx", "somnec2d")
    for name in (solver, generator):
        if digest(build / folder / name) != hashes[name]["sha256"]:
            raise ValueError(f"unexpected executable {name}")
    (work / "case.nec").write_bytes(data)
    setup = (
        ("".join(f"{x:>10}" for x in grid) + "    0\n").encode()
        if fixed
        else driver.Ground(*grid).stdin(driver.DX)
    )
    driver.invoke(build / folder / generator, setup, work)
    log = (work / f"{generator}.stdout").read_text()
    if "NO CONVERGENCE" in log or "STEP SIZE LIMITED" in log:
        raise ValueError(f"native integration limit for {grid}")
    table = read_grid(work / ("fort.21" if fixed else "SOM2D.NEC"))
    driver.invoke(build / folder / solver, data if fixed else driver.INPUT, work)
    if any((work / f"{name}.stderr").read_bytes() for name in (solver, generator)):
        raise ValueError("unexpected native stderr")
    return table, (work / ("nec.stdout" if fixed else "case.out")).read_text()


def check(build, fixed, work, name, grid, cards, stop_after):
    data = "\n".join([_HEADER, *(_CARDS[x] for x in cards.split()), "EN", ""]).encode("ascii")
    dialect = "fixed-bz" if fixed else "free"
    table, listing = native(build, fixed, work, data, grid)
    feeds = listing.count("ANTENNA INPUT PARAMETERS")
    stop = "ERROR IN GROUND PARAMETERS" in listing
    if stop != (stop_after is not None) or (
        stop and (feeds != stop_after or "RUN TIME =" in listing)
    ):
        raise AssertionError(f"unexpected native stop status for {name} {dialect}")
    failure_line = None
    if stop:
        # Every trigger in these probes is a new solve with one source.
        event = parse_program(data, dialect=dialect).executions[feeds]
        failure_line = event.trigger.line
        eps, sigma = event.model.soil
        requested = complex(eps, -sigma * (299.8 / event.model.f) * 59.96)
        detail = (
            f"COMPLEX DIELECTRIC CONSTANT FROM FILE IS{table.epsc.real:12.5E}{table.epsc.imag:12.5E}\n"
            f"{'REQUESTED':>41}{requested.real:12.5E}{requested.imag:12.5E}"
        )
        if not listing.rstrip().endswith(detail):
            raise AssertionError(f"wrong mismatch details for {name}\n{listing[-200:]}")
    # Three cases intentionally supply a different grid from the first request.
    external = name in ("midpoint", "just_inside", "exact_limit")
    reference = None if stop else read_report(listing)
    for supplied in (table,) if external else (table, None):
        try:
            run = simulate(data, dialect=dialect, ground_table=supplied)
        except Unsupported as e:
            if e.line != failure_line or "single matching SOMNEC" not in str(e):
                raise
        else:
            if stop:
                raise AssertionError(f"{name}: expected table mismatch")
            errors = compare_reports(read_report(run.listing), reference)
            if errors["different_fields"] or errors["width_differences"]:
                raise AssertionError(f"{name}: {errors}")
    sigma = ",".join(re.findall(r"CONDUCTIVITY= *(\S+) MHOS/METER", listing))
    last = "-"
    if reference is not None:
        rows = [t.rows[0] for t in reference.tables if t.kind == "feed"]
        last = str(complex(*rows[-1][6:8]))
    print(name, dialect, "mismatch" if stop else "complete", feeds, sigma or "-", last, sep="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build"))
    build = parser.parse_args().build.resolve()
    print("case\tdialect\tnative\tfeeds\tconductivity\tfinal_Z_ohm")
    for case in _CASES:
        for fixed in (True, False):
            with tempfile.TemporaryDirectory() as temp:
                check(build, fixed, Path(temp), *case)


if __name__ == "__main__":
    main()
