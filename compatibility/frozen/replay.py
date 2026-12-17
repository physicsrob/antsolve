"""Compare scoped GF loads and old-to-new two-ports with fresh two-wire solves."""

import argparse
from decimal import Decimal
import json
from pathlib import Path
import re
import struct

from compatibility.changes.replay import binaries
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.lifetimes.balance import identify, residual
from compatibility.lineage.replay import write_tsv
from compatibility.models.observations import shape
from compatibility.paper_tables import numbers, records
from compatibility.printed.replay import records as blocks
from . import CASES, EVIDENCE, PROGRAMS, deck, preflight, writer

# Pin both reviewed WG payloads per reader before native GF input.
DX = (
    "4efe9fb262290b11e32a62dbdcb05dbb1af9369f66bda7e912f1e5ab1f6484a4",
    "98cb1efed2a04e2e1170a7dc294c0022ff3192c508614f8d3dfaf9e807526ed4",
)
SAVED = {
    "nec": (
        "fc6b28f331c477c44d336ce617faa3b8d94a8e4ba896e6a6668d8506886ca93d",
        "9e50db6e1ea96342ec6a935c60d018b8d3eb12e8578cd9c4e1b2d12201dab905",
    ),
    "nec2dx-bz": DX,
    "nec2dx": DX,
    "nec2d": (
        "29e93a090948647b14e2318ce390f63c1a73b6b8b9636d5ba613c5a17221fdbe",
        "533d9eb08fa48e32ab5595c4a51cf8f9b980077462afdcea11f98cdd3147919f",
    ),
}
POINTS = "STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS"
POWER = re.compile(
    r"(INPUT POWER|RADIATED POWER|STRUCTURE LOSS|NETWORK LOSS|EFFICIENCY) *= +(\S+) (WATTS|PERCENT)"
)
SCOPES = {"-": (), "1-7": range(1, 8), "8-14": range(8, 15), "1-14": range(1, 15)}


def load_fit(magnitudes, loss):
    """Find the load scopes consistent with the printed magnitudes and structure loss."""

    def half(x):
        return Decimal(5).scaleb(x.as_tuple().exponent - 1) if x else 0

    if len(magnitudes) != 14 or min(magnitudes) <= 0:
        raise ValueError("expected fourteen nonzero current magnitudes")
    fits = []
    for ohms in (0, 9):
        for scope, indices in SCOPES.items():
            low = high = 0
            for i, x in enumerate(magnitudes, 1):
                r = ohms * (i == 4) + 5 * (i in indices)
                low += r * (x - half(x)) ** 2
                high += r * (x + half(x)) ** 2
            if low / 2 <= loss + half(loss) and high / 2 >= loss - half(loss):
                fits.append((ohms, scope))
    if len(fits) != 1:
        raise ValueError(f"expected one active load selection, found {fits}")
    return fits[0]


def observe(text, name, reused):
    loaded, selector, group = CASES[name]
    if shape(text, 1) != "14/0" or text.count("FREQUENCY= 2.9980E+02 MHZ") != 1:
        raise ValueError("unexpected geometry or frequency")
    if re.findall(r"NUMBER OF NEW UNKNOWNS IS +(\d+)", text) != (["7"] if reused else []):
        raise ValueError("wrong extension size")
    rows = [(kind, fields) for (_, _, kind, _), fields in records(text, 1)]
    if [k for k, _ in rows] != ["feed"] + ["wire"] * 14:
        raise ValueError("incomplete feed or current table")
    feed = tuple(map(float, rows[0][1]))
    wires = [tuple(map(Decimal, r)) for _, r in rows[1:]]
    drive = (2, 11) if group and loaded else (1, 4)
    if feed[:4] != (*drive, 1, 0) or [w[:2] for w in wires] != [
        (i, 1 + (i > 7)) for i in range(1, 15)
    ]:
        raise ValueError("wrong wire tags or source")
    power = POWER.findall(text)
    if [k for k, _, _ in power] != [
        "INPUT POWER",
        "RADIATED POWER",
        "STRUCTURE LOSS",
        "NETWORK LOSS",
        "EFFICIENCY",
    ]:
        raise ValueError("incomplete power table")
    loss = Decimal(power[2][1])
    old, scope = load_fit([w[8] for w in wires], loss)
    if (old, scope) != (9 * loaded, "1-14" if name == "global" else "8-14" if selector else "-"):
        raise ValueError("load selection mismatch")
    labels = [" ".join(s.split()[:-3]) for s in text.splitlines() if "FIXED IMPEDANCE" in s]
    if len(labels) != bool(selector) + (loaded and not reused):
        raise ValueError("unexpected number of printed loads")
    if not labels:
        title = "LOADING ONLY IN N.G.F. SECTION" if loaded else "THIS STRUCTURE IS NOT LOADED"
        if title not in text:
            raise ValueError("missing loaded/unloaded message")
        labels = ["NGF" if loaded else "-"]
    if not all(Decimal(v).is_finite() for _, v, _ in power):
        raise ValueError("nonfinite power")
    active = "-"
    error = "-"
    if text.count(POINTS) != int(bool(group)) or text.count("NETWORK DATA") != int(bool(group)):
        raise ValueError("unexpected network sections")
    if group:
        # The terminal table and the feed table have identical fixed fields.
        lines = text.split(POINTS)[1].splitlines()
        terms = [numbers("feed", s) for s in lines[4:6]]
        ports = [tuple(map(float, t)) for t in terms]
        if (
            lines[6].strip()
            or sorted(t[:2] for t in ports) != [(1, 4), (2, 11)]
            or ports[-1][:2] != drive
        ):
            raise ValueError("terminal identity mismatch")
        solve = dict(mhz=299.8, terminals=ports, feed=feed)
        active = identify(solve)
        if active != group:
            raise ValueError("unexpected active network")
        error = f"{residual(solve, active)[0]:.5g}"
        rows.extend(("terminal", r) for r in terms)
    # Preserve the small line-loss residual separately for each run.
    data = sha(json.dumps([rows, power[:3] + power[4:]]).encode("ascii"))
    return dict(
        shown="/".join(labels),
        saved_ohm=old,
        scope_5ohm=scope,
        drive=int(feed[1]),
        active=active,
        port_error_A=error,
        R_ohm=feed[6],
        X_ohm=feed[7],
        structure_W=loss,
        network_W=power[3][1],
        tables_sha256=data,
    )


def invoke(exe, folder, data, source=None):
    if exe.name not in PROGRAMS or (b"\nGF\n" in data) != (source is not None):
        raise driver.Guarded("unreviewed program or missing NGF input")
    if source is not None and sha(source) not in SAVED[exe.name]:
        raise driver.Guarded("unreviewed saved dipole")
    folder.mkdir(parents=True)
    original = exe.name == "nec"
    saved = folder / ("fort.20" if original else "NGF2D.NEC")
    if source is not None:
        saved.write_bytes(source)
    (folder / "case.nec").write_bytes(data)
    driver.invoke(exe, data if original else driver.INPUT, folder, timeout=5)
    if (folder / (exe.name + ".stderr")).read_bytes() or (
        source is not None and source != saved.read_bytes()
    ):
        raise ValueError("unexpected diagnostic or altered file")
    return (folder / ("nec.stdout" if original else "case.out")).read_text("ascii"), saved


def prepare(exe, folder, loaded):
    text, path = invoke(exe, folder, writer(loaded))
    if shape(text, 1) != "7/0" or "FUNCTION FILE ON TAPE 20" not in text or list(records(text, 1)):
        raise ValueError("incomplete WG output")
    data = path.read_bytes()
    parts = list(blocks(data))
    code = "q" if exe.name == "nec" else "i"
    header = struct.unpack(f"<4{code}2d4{code}4d2{code}", parts[0])
    if len(parts) != 9 + loaded or header != (
        7,
        7,
        0,
        0,
        1,
        299.8,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        int(loaded),
        1,
    ):
        raise ValueError("unexpected saved geometry or load count")
    if struct.unpack(f"<7{code}", parts[5]) != (1,) * 7:
        raise ValueError("unexpected saved wire tags")
    if (
        struct.unpack(f"<8{code}", parts[-3]) != (1, 1, 7, 7, 0, 0, 0, 49)
        or len(parts[-1]) != 16 * 49
    ):
        raise ValueError("unexpected saved factorization")
    # LD 4 stores R / (segment length in wavelengths), here 9 / (1/14).
    if loaded and struct.unpack("<14d", parts[6]) != (0,) * 6 + (126,) + (0,) * 7:
        raise ValueError("unexpected WG load record")
    return data


def replay(printed, build, control, output):
    preflight()
    programs = (*binaries(printed, control), *((build / p).resolve() for p in PROGRAMS[2:]))
    actual = {e.name: digest(e) for e in programs}
    manifest = json.loads((build / "build.json").read_text())["executables"]
    if tuple(actual) != PROGRAMS or any(actual[p] != manifest[p]["sha256"] for p in PROGRAMS[2:]):
        raise driver.Guarded("unverified programs")
    output.mkdir(parents=True)
    (output / "programs.json").write_text(json.dumps(actual, indent=2) + "\n")
    evidence = []
    for exe in programs:
        base = output / exe.name
        files = {v: prepare(exe, base / ("loaded" if v else "plain"), v) for v in (False, True)}
        for name, (loaded, _, _) in CASES.items():
            source = files[loaded] if name != "global" else None
            probe, full = deck(name), deck(name, True)
            report, path = invoke(exe, base / name, probe, source)
            direct, _ = invoke(exe, base / (name + "_direct"), full)
            a = observe(report, name, source is not None)
            b = observe(direct, name, False)
            if a["tables_sha256"] != b["tables_sha256"]:
                raise ValueError(f"direct control differs for {name}")
            evidence.append(
                dict(
                    program=exe.name,
                    case=name,
                    **a,
                    direct_network_W=b["network_W"],
                    input_sha256=sha(probe),
                    direct_sha256=sha(full),
                    file_sha256=sha(path.read_bytes()) if source is not None else "-",
                )
            )
    output_path = output / EVIDENCE.name
    write_tsv(output_path, evidence)
    return output_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("printed", "build", "control", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = replay(args.printed, args.build, args.control, args.output)
    if args.check and path.read_bytes() != EVIDENCE.read_bytes():
        raise SystemExit(f"{path} differs from recorded load and network evidence")
    print(path)
