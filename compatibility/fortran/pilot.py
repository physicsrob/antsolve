"""Run the archived models and sweep probes through the historical profiles."""

import argparse
import csv
import json
import math
import re
import subprocess
from collections import Counter
from pathlib import Path

from experiments.check_reports import load_pack, ports

from .build import sha
from .driver import CONTROL, DX, PROFILES, Guarded, execute

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1] / "benchmarks"
SEQUENCES = ["FR RP", "FR XQ RP", "FR XQ FR RP", "FR NE XQ RP"]
HEADERS = (
    "profile group case status reason original_sha256 input_sha256 frequencies_MHz source_rows "
    "port_tag_segment_R_X max_Z_rel_PyNEC patterns pattern_MHz rows_per_pattern "
    "zenith_dBi theta90_phi0_dBi peak_dBi peak_abs_PyNEC_dB near_E_sections grid_sha256 listing_sha256"
).split()


def sweep(half, seq, profile):
    """Repeat the PyNEC requests with an explicit 5 by 1 pattern grid."""
    specs = {
        "FR": ((0, 3, 0, 0), (200, 50)),
        "RP": ((0, 5, 1, 0), (0, 0, 45, 0)),
        "NE": ((0, 1, 1, 1), (0.1, 0, 0)),
    }
    records = [
        line
        for line in half.decode("ascii").splitlines()
        if line[:2] in {"CM", "CE", "GW", "GE", "EX"}
    ]
    for card in seq.split():
        fields = card
        if card != "XQ":
            i, f = specs[card]
            if profile.style == "free":
                fields += " " + " ".join(map(str, (*i, *f)))
            else:
                fields += f"{i[0]:3}{i[1]:5}{i[2]:5}{i[3]:5}" + "".join(f"{v:10.1f}" for v in f)
        records.append(fields)
    return ("\n".join(records) + "\nEN\n").encode("ascii")


def fixtures(profile):
    style = profile.style
    if profile == CONTROL:
        for path in sorted((BENCH / "networks" / style).glob("*.nec")):
            yield "networks", path.stem, path.read_bytes(), []
        return
    core = BENCH / ("models" if profile.style == "free" else "fixed")
    checks = load_pack(BENCH, style)
    for path in sorted(core.glob("*.nec")):
        yield "core", path.stem, path.read_bytes(), checks[path.stem][1]
    for group in ("heights", "networks", "nbs"):
        for path in sorted((BENCH / group / style).glob("*.nec")):
            yield group, path.stem, path.read_bytes(), []
    yield "guide", "example1", (BENCH / "guide" / f"example1_{style}.nec").read_bytes(), []
    for seq in SEQUENCES:
        yield (
            "order",
            seq.replace(" ", "_"),
            sweep((core / "half.nec").read_bytes(), seq, profile),
            [],
        )


def listing_hash(text):
    # Exclude only timing records from this secondary, reproducible digest.
    lines = [
        line
        for line in text.splitlines(keepends=True)
        if not line.lstrip().startswith(("FILL=", "RUN TIME =", "CP TIME TAKEN FOR FACTORIZATION"))
    ]
    return sha("".join(lines).encode("ascii"))


def _pattern(block, sweep_case):
    # These fixtures all use the ordinary, unnormalized RP layout.
    rows = [
        (float(s[1:8]), float(s[8:17]), float(s[36:44]))
        for s in block.split("\n ***** DATA CARD NO.")[0].splitlines()
        if re.match(r"^\s*\d+\.\d+\s+\d+\.", s)
    ]
    if len(rows) not in ((5,) if sweep_case else (1860, 3660)):
        raise ValueError(f"unexpected pattern length {len(rows)}")
    ntheta = 5 if sweep_case else len(rows) // 60
    for i, (theta, phi, gain) in enumerate(rows):
        if theta != (45 if sweep_case else 3) * (i % ntheta) or phi != 6 * (i // ntheta):
            raise ValueError("unexpected angular grid")
        if not math.isfinite(gain):
            raise ValueError("nonfinite gain")
    return len(rows), rows[0][2], rows[2 if sweep_case else 30][2], max(r[2] for r in rows)


def extract(text, group, checks):
    sources = list(ports(text))
    frequencies, pattern_mhz = [], []
    for match in re.finditer(r"\bFREQUENCY=\s*(\S+)\s+MHZ|RADIATION PATTERNS", text):
        if match[1]:
            frequencies.append(float(match[1]))
        elif frequencies:
            pattern_mhz.append(frequencies[-1])
        else:
            raise ValueError("pattern before frequency label")
    if not frequencies or not all(map(math.isfinite, frequencies)) or not sources:
        raise ValueError("missing frequency or input parameters")
    error = "-"
    if checks:
        delta = []
        for (tag, idx, z), row in zip(sources, checks, strict=True):
            if (tag, idx) != (int(row["tag"]), int(row["segment"])):
                raise ValueError("feed tag or absolute segment mismatch")
            expected = complex(float(row["R_ohm"]), float(row["X_ohm"]))
            delta.append(abs(z / expected - 1))
        error = f"{max(delta):.9g}"
    patterns = [_pattern(b, group == "order") for b in text.split("RADIATION PATTERNS")[1:]]
    if not patterns and group != "guide":
        raise ValueError("missing radiation pattern")
    if group not in ("guide", "order") and len(patterns) != 1:
        raise ValueError("expected exactly one radiation pattern")
    return dict(
        frequencies_MHz=" ".join(map(str, frequencies)),
        source_rows=len(sources),
        port_tag_segment_R_X=" | ".join(f"{t} {s} {z.real} {z.imag}" for t, s, z in sources),
        max_Z_rel_PyNEC=error,
        patterns=len(patterns),
        pattern_MHz=" ".join(map(str, pattern_mhz)),
        rows_per_pattern=" ".join(str(row[0]) for row in patterns),
        zenith_dBi=" ".join(str(row[1]) for row in patterns),
        theta90_phi0_dBi=" ".join(str(row[2]) for row in patterns),
        peak_dBi=" ".join(str(row[3]) for row in patterns),
        peak_abs_PyNEC_dB=(
            f"{abs(patterns[0][3] - float(checks[0]['peak_dBi'])):.9g}" if checks else "-"
        ),
        near_E_sections=text.count("NEAR ELECTRIC FIELDS"),
        listing_sha256=listing_hash(text),
    )


def pilot(build, directory):
    manifest = (build / "build.json").read_bytes()
    if not {CONTROL.solver, DX.solver} <= json.loads(manifest)["executables"].keys():
        raise ValueError(
            "This pilot needs a build including NEC2DX and the diagnostic capacity control"
        )
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "build.json").write_bytes(manifest)
    with (directory / "results.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(f, HEADERS, restval="-", delimiter="\t", lineterminator="\n")
        writer.writeheader()
        statuses = Counter()
        for profile in (*PROFILES, DX, CONTROL):
            for group, name, original, checks in fixtures(profile):
                out = directory / profile.solver / group / name
                row = dict(
                    profile=profile.solver,
                    group=group,
                    case=name,
                    status="completed",
                    original_sha256=sha(original),
                )
                try:
                    text = execute(build, out, profile, original)
                    index = json.loads((out / "hashes.json").read_text())
                    row.update(
                        input_sha256=index["case.nec"], grid_sha256=index.get(profile.table, "-")
                    )
                    row.update(extract(text, group, checks))
                except Guarded as exc:
                    row.update(status="guarded", reason=str(exc))
                except (ValueError, subprocess.SubprocessError, OSError) as exc:
                    row.update(status="failed", reason=str(exc))
                    print(profile.solver, group, name, exc)
                writer.writerow(row)
                statuses[profile.solver, row["status"]] += 1
    return statuses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--output", type=Path, default=Path(".build/fortran-pilot"))
    parser.add_argument(
        "--check", action="store_true", help="Compare to this host's archived results"
    )
    opts = parser.parse_args()
    stats = pilot(opts.build, opts.output)
    for (profile, state), count in sorted(stats.items()):
        print(profile, state, count)
    if any(state == "failed" for _, state in stats):
        raise SystemExit("Inspect failed cases in the output directory")
    if (
        opts.check
        and (opts.output / "results.tsv").read_bytes() != (HERE / "results.tsv").read_bytes()
    ):
        raise SystemExit("The new results table differs from the archived run")


if __name__ == "__main__":
    main()
