"""Audit the paired-listing inventory. Counts always include the unpaired inputs."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path

from .cases import cases
from .coverage.index import direct_scope, table as evidence_rows
from .fortran.driver import DX, I3, PROFILES, Guarded, prepare
from .models.corpus import table, records, fingerprint
from .lineage.cards import fixed_records
from .printed_candidate import trials

ARCHIVE = Path(__file__).with_name("evidence")
SUITES = ("study", "public", "columns", "transport")
IDENTITY = ("profile", "family", "name")
PUBLIC_PROFILES = {
    "dx": "nec2dx",
    "dx-raw": "nec2dx",
    "free": "nec2d",
    "original": "nec2d",
    "sun4": "nec81",
}


def index(path, keys=IDENTITY):
    with path.open(encoding="utf-8", newline="") as stream:
        result = {}
        for row in csv.DictReader(stream):
            key = tuple(row[field] for field in keys)
            if key in result:
                raise ValueError(f"duplicate row in {path} for {key}")
            result[key] = row
    if not result:
        raise ValueError(f"empty table {path}")
    return result


def _check(actual, expected, description):
    if actual != expected:
        if isinstance(actual, set):
            raise ValueError(
                f"{description}, missing {expected-actual}, unexpected {actual-expected}"
            )
        raise ValueError(f"{description}, got {actual!r}, expected {expected!r}")


def _inputs(suite):
    """Rebuild the expected input inventory independently of the saved comparison."""
    if suite == "public":
        for case in table("cases.tsv"):
            for family, profile in PUBLIC_PROFILES.items():
                style = {"dx": "free", "dx-raw": "original"}.get(family, family)
                digest = case[style + "_sha256"]
                if digest:
                    yield (profile, family, case["name"]), {
                        "source": case["source"],
                        "records_sha256": case["records_sha256"],
                        "input_sha256": digest,
                    }
        return
    if suite == "columns":
        from .transport import delimited

        for fixed, free in zip(cases("fixed"), cases("free"), strict=True):
            digest = sha256(fixed.data).hexdigest()
            keys = {
                "original_sha256": digest,
                "free_sha256": sha256(free.data).hexdigest(),
                "respelled_sha256": sha256(delimited(fixed.data)).hexdigest(),
                "same_numbers": str(
                    fingerprint(fixed_records(fixed.data)) == fingerprint(records(free.data))
                ),
            }
            try:
                prepare(fixed.data, I3, native_capacity=True)
            except Guarded:
                keys.update(input_sha256="", reference="guarded")
            else:
                keys.update(input_sha256=digest, reference="completed")
            yield (I3.solver, fixed.family, fixed.name), keys
        return
    for profile in (DX, *PROFILES):
        for case in cases(profile.style):
            keys = {"original_sha256": sha256(case.data).hexdigest()}
            try:
                prepared, _ = prepare(case.data, profile, native_capacity=True)
            except Guarded as exc:
                if suite == "transport":
                    from .transport import WIDTH_REASONS, abbreviate

                    if str(exc) not in WIDTH_REASONS:
                        continue
                    adapted = abbreviate(case.data)
                    keys.update(original_guard=str(exc), trial_sha256=sha256(adapted).hexdigest())
                    try:
                        prepared, _ = prepare(adapted, profile)
                    except Guarded:
                        prepared = None
                else:
                    prepared = None
            else:
                if suite == "transport":
                    continue
            if prepared is not None:
                keys["input_sha256"] = sha256(prepared).hexdigest()
                keys["reference"] = "completed"
            else:
                keys["input_sha256"] = ""
            family = "spelling" if suite == "transport" else case.family
            yield (profile.solver, family, case.name), keys


def _readers(path, selected):
    plot = index(path / "reader.csv")
    lwa = index(path / "lwa.csv")
    for reader in (plot, lwa):
        _check(set(reader), selected, f"reader inventory in {path}")
    results = Counter()
    for key in selected:
        p, r = plot[key], lwa[key]
        _check(p["reference"], p["candidate"], f"plot-antenna changed for {key}")
        _check(p["comparable"], str(p["reference"] == "recovered"), f"reader status for {key}")
        results["plot_" + p["reference"]] += 1
        for part in ("impedance", "pattern"):
            ref = r["reference_" + part]
            _check(r["candidate_" + part], ref, f"LSL {part} changed for {key}")
            results[f"lsl_{part}_{ref}"] += 1
    return results


def audit(root=ARCHIVE):
    """Check input lineage, completeness, status semantics and reader projections."""
    hashes = {r["binary"]: r["sha256"] for r in table("evidence/engines.tsv")}
    lineage = json.loads((ARCHIVE.parent / "lineage/evidence/build.json").read_bytes())
    hashes[I3.solver] = lineage["readers"][I3.solver]["binary_sha256"]
    groups = {}
    readers = Counter()
    for suite in SUITES:
        path = root / suite
        rows = index(path / "comparison.csv")
        expected = dict(_inputs(suite))
        _check(set(rows), set(expected), f"input inventory in {path}")
        selected = set()
        for key, row in rows.items():
            profile, family, _ = key
            group = (suite, profile, family if suite == "public" else "-")
            stats = groups.setdefault(group, Counter())
            stats["inputs"] += 1
            _check(row["backend"], "torch", f"backend in {key}")
            for field, value in expected[key].items():
                _check(row[field], value, f"{field} in {key}")
            if suite == "columns" and row["respelled_free"] == "completed":
                _check(row["respelled_free_body_equal"], "True", f"respelled control for {key}")
            reference, candidate = row["reference"], row["candidate"]
            if reference == "completed":
                _check(row["reference_binary"], hashes[profile], f"reference build in {key}")
                if candidate not in ("Unsupported", "completed"):
                    raise ValueError(f"unexpected candidate status for {key}")
            else:
                if reference not in ("known_failure", "guarded"):
                    raise ValueError(f"unexpected reference status for {key}")
                _check(candidate, "not_run", f"candidate on unpaired input {key}")
            stats[reference] += 1
            if candidate != "completed":
                stats[candidate] += 1
                _check(row["identity"], "uncompared", f"identity for {key}")
                _check(row["printed_values"], "", f"numerical claim for {key}")
                continue
            _check(row["identity"], "matched", f"layout for {key}")
            _check(row["candidate_trace"], row["reference_trace"], f"execution trace for {key}")
            _check(row["width_differences"], "0", f"widths for {key}")
            n, count = int(row["different_fields"]), int(row["printed_fields"])
            if not 0 <= n <= count or count == 0 or not row["reference_trace"]:
                raise ValueError(f"invalid numerical coverage for {key}")
            _check(row["printed_values"], "different" if n else "equal", f"values for {key}")
            stats["layout"] += 1
            stats["fields"] += count
            stats["differences"] += n
            stats["equal"] += int(n == 0)
            selected.add(key)
        if suite in ("study", "public"):
            readers.update(_readers(path, selected))
    challenges = index(root / "study/challenges.csv", ("profile", "listing", "mutation"))
    guide = index(root / "study/guide.csv", ("profile", "trigger", "metric"))
    for key, row in challenges.items():
        _check(row["observed"], row["expected"], f"corruption challenge {key}")
    variants = Counter(k[:2] for k in challenges)
    profiles = {DX.solver, *(p.solver for p in PROFILES)}
    _check(
        dict(variants),
        {(p, f): 27 for p in profiles for f in ("candidate.out", "case.out")},
        "challenges",
    )
    _check(dict(Counter(k[0] for k in guide)), {p: 13 for p in profiles}, "guide anchors")
    return groups, readers


def audit_fixed(path):
    """Join the historical study to the exact fixed inputs, including exclusions."""
    expected = {(t.case.family, t.case.name): t for t in trials()}
    counts = Counter()
    for _, row in evidence_rows(path):
        key = row["family"], row["name"]
        trial = expected.pop(key, None)
        if trial is None:
            raise ValueError(f"unexpected or duplicate fixed input {key}")
        _check(row["input_sha256"], sha256(trial.case.data).hexdigest(), f"fixed bytes {key}")
        _check(row["source"], trial.source, f"fixed source {key}")
        scope = direct_scope(row)
        _check(scope == "guard", bool(trial.guard), f"fixed guard {key}")
        if trial.guard:
            _check(row["note"], trial.guard, f"fixed exclusion {key}")
            _check(row["reference_hash"], "-", f"guarded reference {key}")
        elif trial.fingerprint:
            _check(row["reference_hash"], trial.fingerprint, f"fixed reference {key}")
        counts["inputs"] += 1
        counts[row["reference"]] += 1
        if scope == "declined":
            counts["Unsupported"] += 1
        elif scope in ("paired", "projected"):
            counts["layout" if scope == "paired" else "projected"] += 1
            counts["equal"] += int(int(row["different_fields"]) == 0)
    if expected:
        raise ValueError(f"missing fixed input {next(iter(expected))}")
    return counts


def primary(groups, root=ARCHIVE):
    """Each profile counts one serialization per case. Do not pool profiles."""
    result = {}
    if root.resolve() == ARCHIVE.resolve():
        result["1981 fixed"] = audit_fixed(ARCHIVE.parent / "printed_candidate/results.tsv")
    elif (root / "printed-candidate").exists():
        result["1981 fixed"] = audit_fixed(root / "printed-candidate/results.tsv")
    result["NEC2DX free"] = groups["study", DX.solver, "-"] + groups["public", DX.solver, "dx"]
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", nargs="?", type=Path, default=ARCHIVE)
    args = ap.parse_args()
    groups, readers = audit(args.directory)
    print("Primary trials (separate inputs for each profile)")
    print(
        "profile",
        "inputs",
        "native",
        "guarded",
        "declined",
        "compared",
        "layout",
        "equal",
        sep="\t",
    )
    profiles = primary(groups, args.directory)
    if "1981 fixed" not in profiles:
        print("1981 fixed results absent from this directory")
    for label, c in profiles.items():
        print(
            label,
            c["inputs"],
            c["completed"],
            c["guarded"],
            c["Unsupported"],
            c["layout"] + c["projected"],
            c["layout"],
            c["equal"],
            sep="\t",
        )
    print(
        "Compared includes tables checked after removing verified storage messages. Layout excludes those cases."
    )
    print("Other profiles and input variants, including the components of the NEC2DX free total")
    fields = ("inputs", "completed", "guarded", "known_failure", "Unsupported", "layout", "equal")
    print("suite profile variant", *fields, sep="\t")
    for key, counts in groups.items():
        print(" ".join(key), *(counts[k] for k in fields), sep="\t")
    print("Reader projections on paired study and public listings")
    for label, count in sorted(readers.items()):
        print(label, count, sep="\t")
    print(
        "Counts repeat models across profiles and serializations. Equal refers to decoded table fields."
    )


if __name__ == "__main__":
    main()
