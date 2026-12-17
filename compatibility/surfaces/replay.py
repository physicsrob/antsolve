"""Historical NEC vs fixed-column NEC2DX on the remaining audited public cases."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from decimal import Decimal
import json
from pathlib import Path
import re

from compatibility.fortran import driver, pilot
from compatibility.fortran.build import digest
from compatibility.historical import replay as history
from compatibility.lineage.replay import write_tsv
from compatibility.models import corpus
from compatibility.printed.replay import verify_build

from . import HERE, inspect
from .catalog import catalog
from .listing import changes, read


@dataclass
class Run:
    frequencies: list
    body: str
    fingerprint: str


def run(folder, exe, deck, plan):
    folder.mkdir(parents=True)
    (folder / "case.nec").write_bytes(deck)
    dx = exe.name == "nec2dx-bz"
    driver.invoke(exe, driver.INPUT if dx else deck, folder)
    if (folder / (exe.name + ".stderr")).stat().st_size:
        raise ValueError(f"unexpected stderr in {folder}")
    text = (folder / ("case.out" if dx else exe.name + ".stdout")).read_text(encoding="ascii")
    blocks = history.blocks(plan.equations) if exe.name == "nec" else ()
    history.check_storage(folder, text, plan.equations, blocks)
    return Run(read(text, plan), history.body(text), pilot.listing_hash(text))


def single(deck, plan, f):
    """Diagnostic only. Replace exactly one FR card. Keep the sweep intact."""
    if f not in plan.mhz:
        raise ValueError("unreviewed frequency")
    card = corpus._card(("FR", 0, 1, 0, 0, f), fixed=True).encode("ascii")
    data, n = re.subn(rb"(?m)^FR.*$", card, deck)
    case = inspect(data)
    if n != 1 or case != replace(plan, mhz=(f,)):
        raise ValueError("single-frequency plan changed")
    return data, case


def compare(name, plan, runs, ledger):
    printed, core, dx = runs
    cols = Counter()
    counts = Counter()
    diffs = Counter()
    for f, a, b, c in zip(
        plan.mhz, printed.frequencies, core.frequencies, dx.frequencies, strict=True
    ):
        for k, row in a:
            counts[k] += 1
            cols[k] += len(row)
        for label, left in (("nec", a), ("nec-in-core", b)):
            for r in changes(left, c):
                ledger.append(dict(name=name, mhz=f, program=label, **r))
                diffs[label + "_tokens"] += 1
                if label == "nec" and not r["signed_zero"]:
                    diffs[r["kind"]] += 1
                    if r["field"] == "total_dB":
                        diffs["gain"] += 1
    blocks = history.blocks(plan.equations)
    summary = dict(
        name=name,
        equations=plan.equations,
        blocks=" ".join(map(str, blocks)) or "-",
        frequencies=len(plan.mhz),
        fields=cols.total(),
        differences=sum(diffs[k] for k in counts),
        directions=counts["pattern"],
        total_gain_diffs=diffs["gain"],
        tokens=diffs["nec_tokens"],
        core_tokens=diffs["nec-in-core_tokens"],
        body_equal=int(printed.body == dx.body),
        core_body_equal=int(core.body == dx.body),
    )
    for kind in ("feed", "terminal", "power", "wire", "patch", "NE", "ground", "pattern", "range"):
        summary[kind + "_rows"] = counts[kind]
        summary[kind + "_diffs"] = diffs[kind]
    return summary


def sweeps(name, f, sweep, fresh):
    def count(a, b):
        return sum(1 for _ in changes(a, b))

    row = dict(name=name, mhz=f)
    for key, rows in (("sweep", sweep), ("fresh", fresh)):
        row[key + "_nec_vs_dx"] = count(rows[0], rows[2])
        row[key + "_core_vs_dx"] = count(rows[1], rows[2])
    for label, a, b in zip(("nec", "core", "dx"), sweep, fresh, strict=True):
        row[label + "_vs_fresh"] = count(a, b)
        if any(kind == "terminal" for kind, _ in a):
            for suffix, rows in (("sweep", a), ("fresh", b)):
                row[label + "_" + suffix + "_loss_W"] = next(
                    v[3] for kind, v in rows if kind == "power"
                )
        else:
            row[label + "_sweep_loss_W"] = row[label + "_fresh_loss_W"] = "-"
    return row


def by_field(ledger):
    groups = defaultdict(list)
    for row in ledger:
        groups[row["program"], row["kind"], row["field"]].append(row)
    for (program, kind, field), items in sorted(groups.items()):
        zeros = sum(x["signed_zero"] for x in items)
        pairs = (
            [(Decimal(x["left"]), Decimal(x["right"])) for x in items] if field != "sense" else []
        )
        yield dict(
            program=program,
            kind=kind,
            field=field,
            differences=len(items) - zeros,
            signed_zeros=zeros,
            max_printed_delta=max((abs(x - y) for x, y in pairs), default="-"),
            largest_abs_value=max((max(abs(x), abs(y)) for x, y in pairs), default="-"),
        )


def replay(printed, build, control, output, check):
    verify_build(printed)
    programs = history.binaries(printed, build, control)
    index, todo = catalog()
    output.mkdir(parents=True)
    hashes = {name: digest(path) for name, path in programs.items()}
    (output / "programs.json").write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n")
    fingerprints = []

    def execute(label, data, case):
        names = ("nec", "nec-in-core", "nec2dx-bz")
        runs = [run(output / "runs" / label / n, programs[n], data, case) for n in names]
        fingerprints.append(
            dict(
                name=label,
                input_sha256=corpus.sha(data),
                **{k: r.fingerprint for k, r in zip(names, runs, strict=True)},
            )
        )
        return runs

    comparisons = []
    ledger = []
    diagnostics = []
    for item in index:
        name = item["name"]
        if name not in todo:
            continue
        deck, plan = todo[name]
        runs = execute(name, deck, plan)
        summary = compare(name, plan, runs, ledger)
        comparisons.append(summary)
        item.update({k: summary[k] for k in item if k in summary})
        if len(plan.mhz) > 1:
            for i, f in enumerate(plan.mhz):
                control_runs = execute(f"{name}-single-{f}", *single(deck, plan, f))
                diagnostics.append(
                    sweeps(
                        name,
                        f,
                        [r.frequencies[i] for r in runs],
                        [r.frequencies[0] for r in control_runs],
                    )
                )
    if ledger:
        write_tsv(output / "ledger.tsv", ledger)
    for filename, rows in (
        ("index", index),
        ("comparisons", comparisons),
        ("sweeps", diagnostics),
        ("fingerprints", fingerprints),
        ("by_field", list(by_field(ledger))),
    ):
        file = output / (filename + ".tsv")
        if rows:
            write_tsv(file, rows)
        else:
            file.touch()
        if check and digest(file) != digest(HERE / file.name):
            raise ValueError(f"recorded results differ for {file.name}")
    for key in ("fields", "differences", "directions", "total_gain_diffs"):
        print(key, sum(row[key] for row in comparisons))
    print("public files", dict(Counter(r["study"] for r in index)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("printed", "build", "control", "output"):
        parser.add_argument("--" + arg, required=True, type=Path)
    parser.add_argument("--check", action="store_true")
    replay(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
