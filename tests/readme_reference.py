"""Reproduce the two README calculations with the local Fortran NEC2DX build.

The user needs one description per design. Here we intentionally use a second
representation of the horizontal dipole as an independent check of the API.
"""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from compatibility.fortran.driver import DX, execute
from compatibility.reports import read_report
from necneo import NEC2, Galerkin
from necneo.design import mesh_for

from .test_readme import DESIGN, ROOT, example


def native(build, directory, data):
    text = execute(build, directory, DX, data)
    if (directory / "nec2dx.stderr").read_bytes():
        raise ValueError("unexpected diagnostics from NEC2DX")
    if (directory / "case.nec").read_bytes() != data:
        raise ValueError("reference input changed")
    return text


def vertical(build, folder):
    """Count identical lines on this build without defining a new compatibility threshold."""
    data = (ROOT / "examples/vertical.nec").read_bytes()
    reference = native(build, folder / "vertical", data)
    candidate = NEC2().simulate(data).listing
    timing = ("NUMERICAL ELECTROMAGNETICS CODE", "FILL=", "RUN TIME =")

    def records(text):
        lines = text.splitlines(keepends=True)
        omit = [i for i, line in enumerate(lines, 1) if line.lstrip().startswith(timing)]
        body = "".join(line for i, line in enumerate(lines, 1) if i not in omit)
        return len(lines), omit, sha256(body.encode("ascii")).hexdigest()

    count, omitted, digest = records(reference)
    new_count, new_omitted, new_digest = records(candidate)
    if (count, omitted) != (new_count, new_omitted):
        raise ValueError("different number or position of variable records")
    return dict(
        input_sha256=sha256(data).hexdigest(),
        report_lines=count,
        omitted_lines=omitted,
        fortran_listing_sha256_without_banner_or_timings=digest,
        candidate_listing_sha256_without_banner_or_timings=new_digest,
    )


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
    for method in (NEC2(), Galerkin()):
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
