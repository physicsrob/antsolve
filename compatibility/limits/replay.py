"""Exercise ordinary and normalized table boundaries on four native executables."""

import argparse
from decimal import Decimal
from itertools import takewhile
from pathlib import Path
import re
import struct

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.lineage.replay import write_tsv
from compatibility.models import observations as obs
from compatibility.printed import replay as printed_run
from . import CAPACITY, PROFILES, cases, input_bytes

REFERENCE = Path(__file__).with_name("results.tsv")


def section(lines, title, offset):
    (i,) = (i for i, line in enumerate(lines) if title in line)
    values = list(takewhile(str.strip, lines[i + offset :]))
    if not values:
        raise ValueError(f"missing rows in {title}")
    return [s.split() for s in values]


def factors(report):
    return re.findall(r"NORMALIZATION FACTOR\s*=\s*(\S+)", report)


def angles(table):
    return [tuple(map(Decimal, row[:2])) for row in table]


def normalized_points(rows):
    # Fortran fills down each of three columns before advancing to the next.
    columns = [[], [], []]
    for i, row in enumerate(rows):
        if len(row) not in (3, 6, 9) or (len(row) != 9 and i < len(rows) - 1):
            raise ValueError("malformed normalized gain row")
        for j in range(0, len(row), 3):
            columns[j // 3].append(row[j : j + 3])
    return [item for column in columns for item in column]


def verify_angles(ordinary, normalized, program, card):
    """Validate each print rule independently. Bind the samples by ordinal."""
    _, _, nt, nphi, _, theta, phi, dtheta, dphi = card.split()
    nt, nphi = int(nt), int(nphi)
    if len(ordinary) != nt * nphi:
        raise ValueError("missing ordinary angles")

    def fp(x):
        if program == "nec81":
            return struct.unpack("=f", struct.pack("=f", x))[0]
        return x

    start, step = fp(float(theta)), fp(float(dtheta))
    azimuth, dazimuth = fp(float(phi)), fp(float(dphi))
    repeated = fp(start - step)
    d = 0
    for k, angle in enumerate(angles(ordinary)):
        u, v = divmod(k, nt)
        if v == 0:
            repeated = fp(start - step)
        repeated = fp(repeated + step)
        # The fixtures have only zero or one azimuth increment.
        expected = Decimal(f"{fp(azimuth+u*dazimuth):.2f}")
        if angle != (Decimal(f"{repeated:.2f}"), expected):
            raise ValueError("ordinary angle differs")
        if k < len(normalized):
            calc = fp(start + fp(v * step))
            norm = tuple(map(Decimal, normalized[k][:2]))
            if norm != (Decimal(f"{calc:.2f}"), expected):
                raise ValueError("normalized angle differs")
            d += angle != norm
    return d


def radiation(report, program, card):
    n = int(card.split()[2]) * int(card.split()[3])
    lines = report.splitlines()
    (mark,) = (i for i, line in enumerate(lines) if "RADIATION PATTERNS" in line)
    ordinary = [
        (line[:8], line[8:17], line[36:44]) for line in takewhile(str.strip, lines[mark + 5 :])
    ]
    kept = min(n, CAPACITY[program])
    data = normalized_points(section(lines, "NORMALIZED GAIN", 8))
    (factor,) = factors(report)
    gains = [Decimal(row[2]) for row in ordinary]
    if len(ordinary) != n or len(data) != kept:
        raise ValueError("unmatched ordinary and normalized angles")
    if Decimal(factor) != max(gains[:kept]) or max(Decimal(row[2]) for row in data) != 0:
        raise ValueError("unexpected peak normalization")
    # Every dB value is printed independently to two places.
    if any(
        abs(raw - Decimal(factor) - Decimal(row[2])) > Decimal(".01")
        for raw, row in zip(gains[:kept], data, strict=True)
    ):
        raise ValueError("normalized gain disagrees with paired samples")
    return n, kept, str(max(gains)), factor, "-", verify_angles(ordinary, data, program, card)


def receiving(report, n):
    lines = report.splitlines()
    currents = section(lines, "RECEIVING PATTERN PARAMETERS", 8)
    normalized = section(lines, "NORMALIZED RECEIVING PATTERN", 10)
    limit = min(n, 200)
    if (
        len(currents) != n
        or len(normalized) != limit
        or angles(currents[:limit]) != angles(normalized)
    ):
        raise ValueError("unmatched receiving directions")
    if ("ARRAY TRUNCATED" in report) != (n > limit):
        raise ValueError("unexpected receiving warning")
    (scale,) = factors(report)
    bad = sum(not Decimal(s[3]).is_finite() for s in normalized)
    if not bad and (
        Decimal(scale) != max(Decimal(v[2]) for v in currents[:limit])
        or max(Decimal(row[3]) for row in normalized) != 1
    ):
        raise ValueError("unexpected current factor")
    return n, limit, max((row[2] for row in currents), key=Decimal), scale, "-", 0


def sweep(report, n, normalized, program):
    if report.count("ANTENNA INPUT PARAMETERS") != n:
        raise ValueError("wrong number of solves")
    lines = report.splitlines()
    if not normalized:
        if "INPUT IMPEDANCE DATA" in report or "INPUT ADMITTANCE DATA" in report or factors(report):
            raise ValueError("plain sweep unexpectedly normalized")
        return n, 0, "-", "-", "-", "-"
    titles = ["INPUT IMPEDANCE DATA"]
    if program == "nec81":
        titles.append("INPUT ADMITTANCE DATA")
    scales = factors(report)
    for title, scale in zip(titles, scales, strict=True):
        rows = section(lines, title, 8)
        if (
            len(rows) != n
            or [Decimal(row[0]) for row in rows] != list(range(250, 250 + n))
            or not Decimal(scale) > 0
        ):
            raise ValueError("unexpected normalized sweep")
    return n, n, "-", scales[0], scales[1] if len(scales) > 1 else "-", "-"


def observe(report, program, controls):
    obs.shape(report, 1)
    if controls[-1].startswith("RP"):
        return radiation(report, program, controls[-1])
    if controls[0].startswith("FR"):
        return sweep(report, int(controls[0].split()[2]), int(controls[1].split()[4]) % 10, program)
    return receiving(report, int(controls[0].split()[2]))


def replay(printed, build, output, check):
    printed = printed.resolve()
    printed_run.verify_build(printed)
    output.mkdir(parents=True)
    summary = []
    for program, profile in PROFILES.items():
        for name, controls in cases(program):
            directory = output / program / name
            sample = input_bytes(program, controls)
            entry = dict(program=program, case=name, input_sha256=sha(sample))
            try:
                actual, _ = driver.prepare(sample, profile)
            except driver.Guarded as exc:
                if name != "sweep41_1" or not str(exc).startswith("normalized sweep"):
                    raise
                summary.append(
                    dict(
                        **entry,
                        outcome="guarded",
                        ordinary="-",
                        normalized="-",
                        peak="-",
                        factor="-",
                        admittance_factor="-",
                        angle_changes="-",
                        truncation="-",
                        nonfinite="-",
                        sent_sha256="-",
                        listing_sha256="-",
                    )
                )
                continue
            if name == "sweep41_1":
                raise ValueError("did not guard normalized 41-point sweep")
            if program == "nec":
                directory.mkdir(parents=True)
                report = printed_run.execute(printed, directory, "nec", actual)
            else:
                report = driver.execute(build, directory, profile, sample)
            ordinary, normalized, peak, factor, yfactor, changed = observe(
                report, program, controls
            )
            bad = len(re.findall(r"(?i)\b(?:NaN|Inf(?:inity)?)\b", report))
            summary.append(
                dict(
                    **entry,
                    outcome="nonfinite" if bad else "finite",
                    ordinary=ordinary,
                    normalized=normalized,
                    peak=peak,
                    factor=factor,
                    admittance_factor=yfactor,
                    angle_changes=changed,
                    truncation=int("TRUNCAT" in report),
                    nonfinite=bad,
                    sent_sha256=sha(actual),
                    listing_sha256=listing_hash(report),
                )
            )
    table = output / "results.tsv"
    write_tsv(table, summary)
    if check and digest(table) != digest(REFERENCE):
        raise ValueError("observed table boundaries differ from the archived results")
    print(
        f"{len(summary)} decisions, {sum(r['outcome']=='guarded' for r in summary)} guarded, {sum(r['outcome']=='nonfinite' for r in summary)} nonfinite"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("printed", "build", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    replay(args.printed, args.build, args.output, args.check)


if __name__ == "__main__":
    main()
