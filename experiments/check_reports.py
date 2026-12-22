"""Check saved single-job NEC reports against the public deck pack using Python alone.

    python3 check_reports.py antsolve-decks.zip /path/to/reports half phased
    python3 check_reports.py extracted-folder /path/to/reports --style fixed

Each result is expected at NAME.out. With no names, try the full 64-case
inventory. Exit 0 for agreement, 1 for any failed check, 2 for invalid usage.
No solver is launched. Only the selected input and pattern tables are checked.
"""

import argparse
import csv
import hashlib
import io
import math
import re
import sys
import zipfile
from pathlib import Path

NUMBER = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][+-]?\d+)?")


def numbers(line):
    return [float(x.upper().replace("D", "E")) for x in NUMBER.findall(line)]


def input_rows(report):
    """Return tag, absolute segment, voltage, current, impedance and power."""
    inside = False
    for line in report.splitlines():
        title = " ".join(line.upper().replace("-", " ").split())
        if "ANTENNA INPUT PARAMETERS" in title:
            inside = True
            continue
        if not inside:
            continue
        if any(
            x in title
            for x in (
                "CURRENTS AND LOCATION",
                "POWER BUDGET",
                "RADIATION PATTERNS",
                "STRUCTURE EXCITATION",
                "NETWORK DATA",
                "FREQUENCY=",
            )
        ):
            inside = False
            continue
        if not re.match(r"^\s*\d+\s*\*?\s+\d+\s*", line):
            continue
        f = numbers(line)
        if len(f) != 11 or not all(map(math.isfinite, f)) or not all(x.is_integer() for x in f[:2]):
            raise ValueError("Malformed input row")
        yield int(f[0]), int(f[1]), complex(*f[2:4]), complex(*f[4:6]), complex(*f[6:8]), f[10]


def ports(report):
    for tag, segment, v, i, z, power in input_rows(report):
        yield tag, segment, z


def pattern(report, nt):
    """Read total gain on the expected RP grid with theta varying first."""
    found = False
    k = 0
    total = 0.0
    peak = -math.inf
    for line in report.splitlines():
        if "RADIATION PATTERNS" in " ".join(line.upper().replace("-", " ").split()):
            if found:
                raise ValueError("Expected a single pattern table")
            found = True
            continue
        if not found or not re.match(r"^\s*\d+\.?\d*\s+\d", line):
            continue
        f = numbers(line)
        if len(f) != 11 or not all(map(math.isfinite, f)):
            raise ValueError("Malformed pattern row")
        theta, phi = 3 * (k % nt), 6 * (k // nt)
        if (f[0], f[1]) != (theta, phi):
            raise ValueError(f"Wrong RP order or missing angle, expected ({theta}, {phi})")
        gain = f[4]
        if gain > 100:
            raise ValueError("Unexpected total gain")
        weight = 0.5 if k % nt in (0, nt - 1) else 1.0
        total += weight * math.sin(math.radians(theta)) * 10 ** (gain / 10)
        peak = max(peak, gain)
        k += 1
    if k != nt * 60:
        raise ValueError(f"Expected {nt * 60} directions, found {k}")
    return peak, total * math.radians(3) / 120


def check(text, expected, ground):
    rows = list(input_rows(text))
    if len(rows) != len(expected):
        raise ValueError(f"Expected {len(expected)} feeds, found {len(rows)}")
    errors = []
    for (tag, seg, v, i, z, power), ref in zip(rows, expected, strict=True):
        if (tag, seg) != (int(ref["tag"]), int(ref["segment"])):
            raise ValueError("Wrong tag, absolute segment or feed order")

        def measured(re, im):
            return complex(float(ref[re]), float(ref[im]))

        errors.append(
            [
                abs(v / measured("V_re", "V_im") - 1),
                abs(i / measured("I_re", "I_im") - 1),
                abs(z / measured("R_ohm", "X_ohm") - 1),
                abs(power / float(ref["P_W"]) - 1),
            ]
        )
    peak, sky = pattern(text, 61 if int(ground) == -1 else 31)
    v, i, z, p = map(max, zip(*errors, strict=True))
    return dict(
        V_rel=v,
        I_rel=i,
        Z_rel=z,
        P_rel=p,
        peak_db=abs(peak - float(expected[0]["peak_dBi"])),
        sky_abs=abs(sky - float(expected[0]["sky_fraction"])),
    )


def passed(errors):
    # Initial screening tolerances, not an internal solver qualification.
    limits = dict(V_rel=1e-3, I_rel=1e-3, Z_rel=1e-3, P_rel=2e-3, peak_db=0.05, sky_abs=0.02)
    return all(0 <= errors[k] <= v for k, v in limits.items())


def load_pack(path, style):
    def contents(read):
        def table(name):
            return csv.DictReader(io.StringIO(read(name).decode("ascii")))

        models = {}
        folder = "models" if style == "free" else "fixed"
        for r in table("inventory.csv"):
            name = r["name"]
            if not re.fullmatch(r"[a-zA-Z0-9_]+", name) or name in models:
                raise ValueError("Invalid inventory name")
            digest = hashlib.sha256(read(f"{folder}/{name}.nec")).hexdigest()
            if digest != r[style + "_sha256"]:
                raise ValueError(f"Checksum mismatch in {name}")
            models[name] = (int(r["gn"]), [])
        for row in table("checks.csv"):
            if row["style"] == style:
                models[row["name"]][1].append(row)
        if not models or any(not rows for gn, rows in models.values()):
            raise ValueError("Missing cases or reference feeds")
        return models

    if path.is_dir():
        return contents(lambda rel: (path / rel).read_bytes())
    with zipfile.ZipFile(path) as z:
        return contents(z.read)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("pack", type=Path)
    parser.add_argument("reports", type=Path)
    parser.add_argument("cases", nargs="*")
    parser.add_argument("--style", choices=("free", "fixed"), default="free")
    args = parser.parse_intermixed_args()
    try:
        models = load_pack(args.pack, args.style)
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as exc:
        parser.error(str(exc))
    if set(args.cases) - models.keys():
        parser.error("Unknown case")
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(
        ("case", "status", "V_rel", "I_rel", "Z_rel", "P_rel", "peak_db", "sky_abs", "detail")
    )
    ok = True
    for name in args.cases or models:
        ground, expected = models[name]
        try:
            text = (args.reports / (name + ".out")).read_text()
            result = check(text, expected, ground)
            status = "ok" if passed(result) else "different"
            output.writerow([name, status, *[f"{v:.7g}" for v in result.values()], ""])
        except (OSError, ValueError) as exc:
            status = "error"
            output.writerow([name, status, "", "", "", "", "", "", str(exc)])
        ok &= status == "ok"
    return int(not ok)


if __name__ == "__main__":
    raise SystemExit(main())
