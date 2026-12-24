"""Reproduce the README and worked examples with the local Fortran NEC2DX build.

The user needs one description per design. Here we intentionally use a second
representation of the horizontal dipole as an independent check of the API.
"""

import argparse
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from compatibility.fortran.driver import DX, execute
from compatibility.reports import read_report
from antsolve import NEC2, DefaultSolver
from antsolve.design import mesh_for

from .test_readme import DESIGN, ROOT, example


def native(build, directory, data):
    text = execute(build, directory, DX, data)
    if (directory / "nec2dx.stderr").read_bytes():
        raise ValueError("unexpected diagnostics from NEC2DX")
    if (directory / "case.nec").read_bytes() != data:
        raise ValueError("reference input changed")
    return text


def compare(data, reference, *, record_rounding=False):
    """Compare every line outside the banner and timings, including signed zeros."""
    candidate = NEC2().simulate(data).listing
    timing = ("NUMERICAL ELECTROMAGNETICS CODE", "FILL=", "RUN TIME =")

    def records(text):
        lines = text.splitlines(keepends=True)
        omit = [i for i, line in enumerate(lines, 1) if line.lstrip().startswith(timing)]
        body = "".join(line for i, line in enumerate(lines, 1) if i not in omit)
        return lines, omit, sha256(body.encode("ascii")).hexdigest()

    lines, omitted, digest = records(reference)
    new_lines, new_omitted, new_digest = records(candidate)
    if omitted != new_omitted:
        raise ValueError("different number or position of variable records")
    differences = []
    phase = []
    field = []
    for i, (a, b) in enumerate(zip(lines, new_lines, strict=True), 1):
        if i in omitted or a == b:
            continue
        parts, new = a.split(), b.split()
        current = len(parts) == len(new) == 10 and parts[0].isdigit() and parts[1].isdigit()
        if (
            current
            and parts[4] == "-0.0000"
            and new[4] == "0.0000"
            and a.replace(" -0.0000 ", "  0.0000 ", 1) == b
        ):
            differences.append(i)
            continue
        # Report a one-unit change in the last printed current phase digit separately.
        if (
            record_rounding
            and current
            and a.rpartition(" ")[0] == b.rpartition(" ")[0]
            and abs(Decimal(parts[-1]) - Decimal(new[-1])) == Decimal("0.001")
        ):
            phase.append(
                dict(
                    line=i,
                    segment=int(parts[0]),
                    fortran_deg=parts[-1],
                    candidate_deg=new[-1],
                )
            )
            continue
        # A field magnitude has a format-dependent exponent. Count the row as different.
        if (
            record_rounding
            and len(parts) == len(new) == 12
            and parts[7] == "LINEAR"
            and a.replace(parts[8], new[8], 1) == b
        ):
            original = Decimal(parts[8])
            if abs(original - Decimal(new[8])) == Decimal(1).scaleb(original.as_tuple().exponent):
                field.append(
                    dict(
                        line=i,
                        theta_deg=parts[0],
                        phi_deg=parts[1],
                        fortran=parts[8],
                        candidate=new[8],
                    )
                )
                continue
        raise ValueError(f"unexpected difference on line {i}")
    summary = dict(
        input_sha256=sha256(data).hexdigest(),
        report_lines=len(lines),
        matching_fixed_lines=len(lines) - len(omitted) - len(differences) - len(phase) - len(field),
        signed_zero_differences=differences,
        omitted_lines=omitted,
        fortran_listing_sha256_without_banner_or_timings=digest,
        candidate_listing_sha256_without_banner_or_timings=new_digest,
    )
    if record_rounding:
        summary["current_phase_differences"] = phase
        summary["e_theta_magnitude_differences"] = field
    return summary


def vertical(build, folder):
    data = (ROOT / "examples/vertical.nec").read_bytes()
    return compare(data, native(build, folder / "vertical", data))


def yagi(build, folder, name):
    data = (ROOT / f"examples/yagi-{name}.nec").read_bytes()
    text = native(build, folder / name, data)
    summary = compare(data, text, record_rounding=name in ("robust", "margin", "default"))
    if name == "trimmed" and summary["signed_zero_differences"]:
        raise ValueError("trimmed Yagi listing differs from NEC2DX")

    # Derive all metrics directly from the independent Fortran feed and pattern tables.
    long_boom = name in ("dk7zb", "redesign", "robust", "margin", "default")
    frequencies = np.linspace(430, 440, 41).tolist() if long_boom else range(420, 451)
    angles = [(90, phi) for phi in range(0, 361, 1 if long_boom else 5)]
    tables = read_report(text).tables
    feeds = [t for t in tables if t.kind == "feed"]
    patterns = [t for t in tables if t.kind == "RP"]
    sweep = []
    for mhz, feed, pattern in zip(frequencies, feeds, patterns, strict=True):
        if mhz != feed.frequency_mhz or mhz != pattern.frequency_mhz:
            raise ValueError("unexpected frequency")
        if [row[:2] for row in pattern.rows] != angles:
            raise ValueError("unexpected Yagi pattern")
        (port,) = feed.rows
        z = complex(*port[6:8])
        rho = abs((z - 50) / (z + 50))
        realized = pattern.rows[0][4] + 10 * np.log10(1 - rho**2)
        swr = (1 + rho) / (1 - rho)
        if name == "trimmed" and not (swr < 2 and realized >= 7):
            raise ValueError(f"trimmed Yagi missed the target at {mhz} MHz")
        sweep.append(
            dict(
                mhz=mhz,
                impedance_ohm=[z.real, z.imag],
                forward_dbi=pattern.rows[0][4],
                swr=round(swr, 4),
                realized_dbi=round(float(realized), 4),
            )
        )
        if long_boom:
            peak = max(row[4] for row in pattern.rows if 90 <= row[1] <= 270)
            rejection = pattern.rows[0][4] - peak
            sweep[-1].update(peak_rear_dbi=peak, front_to_rear_db=round(rejection, 2))
            if name == "redesign" and not (rejection >= 29 and realized >= 16 and swr <= 1.5):
                raise ValueError(f"redesign missed the target at {mhz} MHz")
            if name in ("robust", "margin", "default") and not (
                rejection >= 25 and realized >= 16 and swr <= 1.5
            ):
                raise ValueError(f"{name} design missed the target at {mhz} MHz")
    if long_boom:
        # Keep the record compact for the full 41-frequency listings.
        summary["signed_zero_count"] = len(summary.pop("signed_zero_differences"))
        changes = summary.get("e_theta_magnitude_differences", [])
        summary["matching_pattern_rows"] = len(angles) * len(sweep) - len(changes)
    return dict(**summary, fortran_sweep=sweep)


def dipole_deck(height, count):
    """Represent the two arms and 5 cm drive explicitly, keeping the feed fixed."""
    return f"""CE README dipole at {height} m
GW 1 {count} -5 0 {height} -.025 0 {height} .001
GW 2 {count} .025 0 {height} 5 0 {height} .001
GW 3 1 -.025 0 {height} .025 0 {height} .001
GE 1
GN 0 0 0 0 13 .005
FR 0 1 0 0 14.2
EX 0 3 1 0 1
RP 0 2 1 1000 30 90 45 0
EN
""".encode("ascii")


def dipole(build, folder, env, height, step, count):
    data = dipole_deck(height, count)
    report = read_report(native(build, folder / f"dipole-{height}-{count}", data))
    (feed,) = (t.rows[0] for t in report.tables if t.kind == "feed")
    (pattern,) = (t.rows for t in report.tables if t.kind == "RP")
    if [row[:2] for row in pattern] != [(30, 90), (75, 90)]:
        raise ValueError("unexpected pattern directions")
    native_z = complex(*feed[6:8])
    native_gain = np.array([row[4] for row in reversed(pattern)])
    layout = env["dipole"]
    mesh = mesh_for(*layout(6), max_length_m=step)
    if mesh.segment_count != 2 * count + 1:
        raise ValueError("different numbers of wire intervals")
    row = dict(
        height_m=height,
        segments=mesh.segment_count,
        fortran_impedance_ohm=[native_z.real, native_z.imag],
        fortran_dbi=native_gain.tolist(),
        deck_sha256=sha256(data).hexdigest(),
    )
    for method in (NEC2(), DefaultSolver()):
        antenna = method.solve(*layout(height), mesh=mesh, frequency_hz=14.2e6, ground=env["soil"])
        z = antenna.impedance_ohm.item()
        gain = 10 * antenna.gain(azimuth_deg=90, elevation_deg=[15, 60]).log10().numpy()
        (deck,) = method.simulate(data).results
        deck_z = deck.impedances[0]
        deck_gain = deck.observations[0].pattern.total_db[::-1]
        np.testing.assert_allclose(deck_z, z, atol=1e-7, rtol=0)
        np.testing.assert_allclose(deck_gain, gain, atol=1e-8, rtol=0)
        if method.name == "nec2":
            np.testing.assert_allclose(z, native_z, atol=0.0001, rtol=0)
            np.testing.assert_allclose(gain, native_gain, atol=0.005, rtol=0)
        row[method.name] = dict(
            impedance_ohm=[z.real, z.imag],
            dbi=gain.tolist(),
            deck_to_design_delta_ohm=float(abs(deck_z - z)),
            deck_to_design_max_delta_db=float(np.max(np.abs(deck_gain - gain))),
        )
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT / ".build/reference")
    build = parser.parse_args().build.resolve()
    design, _ = example(DESIGN)
    with TemporaryDirectory() as work:
        folder = Path(work)
        output = dict(
            reference_executable_sha256=sha256((build / DX.solver).read_bytes()).hexdigest(),
            vertical=vertical(build, folder),
            yagi={name: yagi(build, folder, name) for name in ("original", "trimmed")},
            yagi_14={
                name: yagi(build, folder, name)
                for name in ("dk7zb", "redesign", "robust", "margin", "default")
            },
            elevation_deg=[15, 60],
            rows=[
                dipole(build, folder, design, h, step, n)
                for step, n in ((0.25, 20), (0.05, 100))
                for h in (6, 12)
            ],
        )
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
