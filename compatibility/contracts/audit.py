"""Inventory free-record fixtures and compare parser decisions, never solver parity."""

import argparse
import csv
import hashlib
import io
import re
from collections import Counter
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMMENTS = {"CM", "CE"}
GEOMETRY = set("GA GC GE GF GM GR GS GW GX SC SM SP".split())
CONTROLS = set("CP EK EN EX FR GD GN KH LD NE NH NT NX PQ PT RP TL WG XQ".split())
BASE = COMMENTS | GEOMETRY | CONTROLS
EXTRA = {"GH", "GP", "PL", "ZO", "Z0"}
MODES = {
    "EK": (-1, 0),
    "EX": range(6),
    "FR": (0, 1),
    "GE": (-1, 0, 1),
    "GN": (-1, 0, 1, 2),
    "LD": range(-1, 6),
    "NE": (0, 1),
    "NH": (0, 1),
    "PL": range(1, 6),
    "PQ": (-1, 0),
    "PT": range(-2, 4),
    "RP": range(7),
    "SP": range(4),
    "XQ": range(4),
}
DIGITS = {"X": 2, "N": 6, "D": 2, "A": 3}
COLUMNS = "family name sha256 jobs parse line blocker selectors".split()


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        data = list(csv.DictReader(stream, delimiter="\t"))
    if not data or any(None in row or not all(row.values()) for row in data):
        raise ValueError(f"missing fields in {path}")
    return data


def selectors(data, *, allow_bad_label=False):
    """Lexical flags for the audited free fixtures. Do not interpret control flow."""
    seen = set()
    previous = ""
    for line in data.decode("ascii").splitlines():
        card = line[:2]
        if card not in BASE | EXTRA and not (allow_bad_label and card == "ZZ"):
            raise ValueError(f"unclassified {card!r}")
        seen.add(card)
        if card not in COMMENTS:
            tokens = line[2:].partition("!")[0].replace(",", " ").split()
            values = [Decimal(v.replace("D", "E")) for v in tokens]
            n = 2 if card in GEOMETRY | {"GP", "GH"} else 4
            if (
                len(values) > (9 if n == 2 else 10)
                or not all(x.is_finite() for x in values)
                or any(x != int(x) for x in values[:n])
            ):
                raise ValueError(f"bad field in {line!r}")
            values += [Decimal(0)] * (10 - len(values))
            a, b = map(int, values[:2])
            c, d = map(int, values[2:4]) if n == 4 else (0, 0)
            if card in MODES:
                mode = b if card == "SP" else a
                seen.add(f"{card}.{mode}")
            if card == "RP" and a != 1:
                if not 0 <= d <= 9999:
                    raise ValueError(f"invalid XNDA in {line!r}")
                for digit, value in zip(DIGITS, f"{d:04}", strict=True):
                    seen.add(f"RP.{digit}{value}")
                if d // 100 % 10:
                    seen.add("RP.norm")
                if values[8]:
                    seen.add("RP.range")
            elif card == "EX":
                if d // 10:
                    seen.add("EX.asym")
                if a in (0, 5) and d % 10:
                    seen.add("EX.norm")
                if a in (1, 2, 3) and max(b, c) > 1:
                    seen.add("EX.scan")
            elif card == "GN":
                if values[5] < 0:
                    seen.add("GN.complex")
                if b:
                    seen.add("GN.screen")
                elif any(values[6:]):
                    seen.add("GN.second")
            elif card in ("NT", "TL") and b == -1:
                seen.add("NT.cancel")
            elif card == "TL" and values[4] < 0:
                seen.add("TL.cross")
            elif card == "GE" and b:
                seen.add("GE.plot")
            elif card == "GW" and not b:
                seen.add("GW.empty")
            elif card == "FR" and b > 1:
                seen.add("FR.sweep")
            elif card == "SC" and previous == "SC":
                seen.add("SC.chain")
        previous = card
    return seen


def describe(family, name, data, program):
    facts = selectors(data, allow_bad_label=family == "probe")
    status, line, blocker = "accepted", "-", "-"
    try:
        program.parse_program(data, "free")
    except program.DeckError as exc:
        status = "unsupported" if isinstance(exc, program.Unsupported) else "invalid"
        line, blocker = str(exc.line), exc.code
    jobs = sum(line.startswith((b"NX", b"EN")) for line in data.splitlines())
    return [
        family,
        name,
        hashlib.sha256(data).hexdigest(),
        str(jobs),
        status,
        line,
        blocker,
        " ".join(sorted(facts)),
    ]


def live(probes=False):
    # Import only in live mode. The historical model classes import NumPy.
    from compatibility import program

    output = io.StringIO()
    table = csv.writer(output, delimiter="\t", lineterminator="\n")
    table.writerow(COLUMNS)
    if probes:
        if __package__:
            from .probes import deck, programs
        else:
            from probes import deck, programs
        for name, lines, dependency in programs():
            table.writerow(describe("probe", name, deck(name, lines, "nec2dx"), program))
        return output.getvalue().encode("utf-8")

    from compatibility import cases
    from compatibility.models import corpus

    for case in cases.cases("free"):
        table.writerow(describe(case.family, case.name, case.data, program))
    for case in corpus.table("cases.tsv"):
        name = case["name"]
        data = (corpus.HERE / "free" / (name + ".nec")).read_bytes()
        row = describe("public", name, data, program)
        if row[2:4] != [case["free_sha256"], case["jobs"]]:
            raise ValueError(f"changed identity for {name}")
        if set(row[-1].split()) & (BASE - COMMENTS | EXTRA) != set(case["cards"].split()):
            raise ValueError(f"changed card index for {name}")
        table.writerow(row)
    return output.getvalue().encode("utf-8")


def validate(requirements, diagnostics, fixtures):
    ids = [r["id"] for r in requirements]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate requirement")
    baseline = [r for r in requirements if r["target"] == "1981"]
    cards = set()
    for row in requirements:
        symbols = set(row["cards"].split()) - {"-"}
        if row["target"] == "1981":
            cards.update(symbols)
        if symbols - BASE - EXTRA:
            raise ValueError(row["cards"])
        if row["candidate"] not in {"partial", "absent", "difference"}:
            raise ValueError(row["candidate"])
        if row["target"] not in {"1981", "free", "ports", "nec81", "xnec2c"}:
            raise ValueError(row["target"])
        for source in row["sources"].split():
            if source == "XNEC" and row["target"] != "1981":
                continue
            match = re.fullmatch(
                r"(MO|NT|RD|CN|WI|PA|[GAMHDXSTUVFJKB])([1-9]\d*)(?:-([1-9]\d*))?", source
            )
            if not match:
                raise ValueError(source)
            prefix, first, last = match.groups()
            if last and int(first) > int(last):
                raise ValueError(source)
            if row["target"] == "1981" and prefix not in {
                "G",
                "A",
                "M",
                "MO",
                "NT",
                "RD",
                "CN",
                "WI",
                "PA",
            }:
                raise ValueError(source)
    if cards != BASE:
        raise ValueError(f"baseline mnemonic mismatch {cards ^ BASE}")
    expected = {f"{k}.{i}" for k, modes in MODES.items() if k != "PL" for i in modes}
    expected |= {f"RP.{digit}{i}" for digit, n in DIGITS.items() for i in range(n)}
    missing = expected - {r["selector"] for r in baseline}
    if missing:
        raise ValueError(f"uncatalogued options {missing}")
    if [int(r["number"]) for r in diagnostics] != list(range(1, 47)):
        raise ValueError("expected the 46 numbered Part III diagnostics")
    targeted = {r["name"] for r in fixtures if r["family"] == "probe"}
    linked = set().union(*(r["probes"].split() for r in requirements)) - {"-"}
    if targeted and targeted != linked:
        raise ValueError(f"unknown or unlinked probes {targeted ^ linked}")
    if len({(r["family"], r["name"]) for r in fixtures}) != len(fixtures):
        raise ValueError("duplicate case")
    for row in fixtures:
        if list(row) != COLUMNS or not re.fullmatch(r"[0-9a-f]{64}", row["sha256"]):
            raise ValueError(row["name"])
        if row["parse"] == "accepted":
            if (row["line"], row["blocker"]) != ("-", "-"):
                raise ValueError(row["name"])
        elif (
            row["parse"] not in {"unsupported", "invalid"}
            or int(row["line"]) < 1
            or row["blocker"] not in row["selectors"].split() + ["EOF"]
        ):
            raise ValueError(row["name"])


def summary(requirements, fixtures):
    print("Candidate scope is provisional. No parity inferred.")
    for target in sorted({r["target"] for r in requirements}):
        group = [r for r in requirements if r["target"] == target]
        print(target, len(group), dict(Counter(r["candidate"] for r in group)))
    for family in sorted({r["family"] for r in fixtures}):
        group = [r for r in fixtures if r["family"] == family]
        print(family, len(group), dict(Counter(r["parse"] for r in group)))
    for label, group in (
        ("in all inputs", fixtures),
        ("in accepted inputs", [r for r in fixtures if r["parse"] == "accepted"]),
    ):
        seen = set().union(*(row["selectors"].split() for row in group))
        print(f"Baseline mnemonics {label}  {len(seen & BASE)}/{len(BASE)}")
        print("Missing", *sorted(BASE - seen))
        for mode in ("EX", "GN", "LD", "PT", "RP", "SP"):
            values = [v for v in MODES[mode] if f"{mode}.{v}" in seen]
            print(mode, *(values or ["-"]))


def paired(fixtures, evidence):
    """Join the exact free inputs to the paired study, keeping guarded rows visible."""
    left = {(r["family"], r["name"]): r for r in fixtures}
    for suite in ("study", "public"):
        with (evidence / suite / "comparison.csv").open(encoding="utf-8", newline="") as stream:
            for right in csv.DictReader(stream):
                if right["profile"] != "nec2dx" or (suite == "public" and right["family"] != "dx"):
                    continue
                family = right["family"] if suite == "study" else "public"
                key = (family, right["name"])
                source = left.pop(key)
                digest = right["original_sha256"] if suite == "study" else right["input_sha256"]
                if right["dialect"] != "free" or digest != source["sha256"]:
                    raise ValueError(f"unmatched source for {key}")
                if right["reference"] == "completed" and right["input_sha256"] != digest:
                    raise ValueError(f"unexpected adaptation for {key}")
                if right["candidate"] == "completed" and source["parse"] != "accepted":
                    raise ValueError(f"replay and parser disagree for {key}")
                yield source, right
    if left:
        raise ValueError(f"missing pair records for {sorted(left)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--live", action="store_true", help="recheck all hashes and parser decisions")
    mode.add_argument("--write", type=Path, help="write live inventory to a new file")
    parser.add_argument(
        "--paired",
        nargs="?",
        const=HERE.parent / "evidence",
        type=Path,
        help="join canonical inputs to a comparison evidence directory",
    )
    parser.add_argument(
        "--probes", action="store_true", help="use synthetic free probe inputs only"
    )
    parser.add_argument("--show", help="select requirement IDs by prefix, e.g. pattern.")
    args = parser.parse_args()
    if args.paired and (args.probes or args.write):
        parser.error("--paired applies only to the canonical inventory")
    if args.write:
        body = live(args.probes)
        with args.write.open("xb") as stream:
            stream.write(body)
        return
    requirements = rows(HERE / "requirements.tsv")
    path = HERE / ("probe_inputs.tsv" if args.probes else "inventory.tsv")
    fixtures = rows(path)
    validate(requirements, rows(HERE / "diagnostics.tsv"), fixtures)
    if args.live and live(args.probes) != path.read_bytes():
        raise SystemExit("Changed inputs or parser decisions. Use --write and inspect the diff.")
    pairs = list(paired(fixtures, args.paired)) if args.paired else []
    if not args.show:
        summary(requirements, fixtures)
        if pairs:
            fields = ("reference", "candidate", "identity", "printed_values")
            totals = Counter((a["parse"], *(b[key] or "-" for key in fields)) for a, b in pairs)
            print("parse", *fields, "inputs", sep="\t")
            for group, count in sorted(totals.items()):
                print(*group, count, sep="\t")
            for a, b in pairs:
                if a["parse"] == "accepted" and b["candidate"] != "completed":
                    print(a["family"], a["name"], b["candidate_note"] or b["reference_note"])
        return
    print(
        "requirement\tscope\tselector\tlexical_examples\taccepted_inputs\tpaired_inputs\tfocused_probes"
    )
    for req in requirements:
        if req["id"].startswith(args.show):
            matches = [r for r in fixtures if req["selector"] in r["selectors"].split()]
            names = [r["family"] + "/" + r["name"] for r in matches]
            count = sum(r["parse"] == "accepted" for r in matches)
            print(
                req["id"],
                req["candidate"],
                req["selector"],
                " ".join(names) or "-",
                count,
                (
                    sum(b["candidate"] == "completed" and a in matches for a, b in pairs)
                    if pairs
                    else "-"
                ),
                req["probes"],
                sep="\t",
            )


if __name__ == "__main__":
    main()
