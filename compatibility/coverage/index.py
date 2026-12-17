"""Resolve curated witness keys against saved results and runnable test names.

Each key names a particular case or mutation. An entry may group several
profiles of exactly that case. A complete index makes no assertion of parity.
"""

import ast
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

from ..contracts.audit import paired, rows
from ..contracts.probes import PROFILES, deck, programs
from ..grammar import PROFILES as READERS, trials
from ..grammar import printed as fixed_grammar
from ..joins import ground
from .. import frozen, impedance, lifetimes, limits, ngf, patch_join
from ..paper_tables import FIELDS
from ..sequences import probes

ROOT = Path(__file__).resolve().parents[2]
ROLES = ("positive", "negative", "interaction")
COLUMNS = ("id", *ROLES, "observation", "open_check")


def table(path):
    if path.suffix == ".jsonl":
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            yield n, json.loads(line)
        return
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t" if path.suffix == ".tsv" else ",")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"malformed row in {path} at line {reader.line_num}")
            yield reader.line_num, row


def report_scope(row):
    # Refusals and guard decisions have no paired listing, even for a familiar deck.
    if row["reference"] in ("guarded", "known_failure") and row["candidate"] == "not_run":
        return "guard"
    if row["reference"] == "completed":
        if row["candidate"] == "Unsupported" and row["identity"] == "uncompared":
            return "declined"
        if row["candidate"] == "completed" and row["identity"] == "matched":
            if row["reference_trace"] == row["candidate_trace"] and row["reference_trace"]:
                different = int(row["different_fields"])
                total = int(row["printed_fields"])
                label = "different" if different else "equal"
                if total > 0 and 0 <= different <= total and row["printed_values"] == label:
                    return "paired"
    raise ValueError(f"review changed report outcome for {row['profile']} {row['name']}")


def direct_scope(row):
    """Distinguish matched layouts from the narrower out-of-core comparison."""
    if row["candidate"] != "completed":
        if any(
            row[key] != "-"
            for key in ("printed_fields", "different_fields", "layout", "candidate_hash")
        ):
            raise ValueError("unpaired comparison claims results")
    if row["reference"] == "guarded" and row["candidate"] == "not_run":
        return "guard"
    if row["reference"] == "completed":
        if row["candidate"] == "Unsupported" and row["layout"] == "-":
            return "declined"
        if row["candidate"] == "completed":
            total, different = int(row["printed_fields"]), int(row["different_fields"])
            if int(row["width_differences"]) or total <= 0 or not 0 <= different <= total:
                raise ValueError("invalid decoded counts")
            if row["layout"] == "matched" and row["storage"] == "memory" and row["timers"] == "0":
                return "paired"
            if (
                row["layout"] == "missing_storage"
                and row["storage"] == "disk"
                and int(row["timers"]) > 0
            ):
                return "projected"
    raise ValueError(f"review changed 1981 comparison for {row['family']}/{row['name']}")


def catalog(root=ROOT):
    """Index one-based local file positions, with exact variant membership."""
    base = root / "compatibility"
    index = {}

    def add(key, scope, path, line, variant):
        source = str(path.relative_to(root))
        item = index.setdefault(key, dict(scope=scope, path=source, lines={}))
        if item["scope"] != scope or item["path"] != source or variant in item["lines"]:
            raise ValueError(f"duplicate or inconsistent evidence for {key} {variant}")
        item["lines"][variant] = line

    def load(prefix, file, keys, scope, variants="", expected=None, **filters):
        path = base / file
        found = set()
        for n, row in table(path):
            if not all(row[k] == v for k, v in filters.items()):
                continue
            key = "/".join([prefix] + [row[k] for k in keys.split()])
            variant = "/".join(row[k] for k in variants.split()) or "result"
            kind = scope(row) if callable(scope) else scope
            add(key, kind, path, n, variant)
            if kind in {"paired", "projected"}:
                index[key].update(
                    profile=row.get("profile", "nec1981"),
                    printed_fields=int(row["printed_fields"]),
                    different_fields=int(row["different_fields"]),
                )
            found.add(key)
        if expected:
            for key in found:
                if set(index[key]["lines"]) != set(expected):
                    raise ValueError(f"missing or unexpected variants of {key}")

    # Only the named build and deck serialization are eligible for a paired row.
    for prefix, profile in (("study", "nec2dx"), ("sun", "nec81")):
        load(prefix, "evidence/study/comparison.csv", "family name", report_scope, profile=profile)
    load(
        "fixed", "evidence/columns/comparison.csv", "family name", report_scope, profile="nec2dx-i3"
    )
    load("edge", "evidence/boundary/comparison.csv", "name", report_scope, profile="nec2dx")
    load(
        "public",
        "evidence/public/comparison.csv",
        "name",
        report_scope,
        profile="nec2dx",
        family="dx",
    )

    # Reuse the exact-byte join for all 150 canonical free inputs. A renamed
    # study deck must never silently resolve to an unrelated set of results.
    for source, observed in paired(rows(base / "contracts/inventory.tsv"), base / "evidence"):
        family = source["family"]
        prefix = "public" if family == "public" else "study/" + family
        if index[prefix + "/" + source["name"]]["scope"] != report_scope(observed):
            raise ValueError(f"canonical scope mismatch for {source['name']}")

    load("legacy", "printed/evidence/runs.tsv", "name", "historical", program="nec")
    load("reader", "printed/evidence/probes.tsv", "name", "historical", program="nec")
    load("guide", "printed/evidence/comparisons.tsv", "name id", "historical", program="nec")
    load("units", "printed/evidence/files.tsv", "name", "historical", "unit", program="nec")
    load("paper", "paper_tables/evidence/fields.tsv", "kind", "historical", "field", program="nec")
    load("stage", "intermediates/stages.tsv", "name", "intermediate", trial="original")
    load("trace", "trace_1981/stages.tsv", "name", "intermediate", "program")
    load("cutoff", "intermediates/cutoff.tsv", "name", "intermediate", trial="original")
    load("move", "changes/results.tsv", "case", "historical", "program", ("nec", "nec2dx-bz"))
    load("surface", "surfaces/comparisons.tsv", "name", "historical")
    load("sweep", "surfaces/sweeps.tsv", "name", "historical", "mhz")
    load("join", "joins/results.tsv", "case", "historical")
    load("diag", "diagnostics/controls.tsv", "case", "historical", "program", ("nec", "nec2dx-bz"))
    load("height", "ground_reference/results.tsv", "case", "native")
    load("xnec", "impedance/sources.tsv", "version", "source")
    inputs = {
        (r["family"], r["name"]): r["input_sha256"]
        for _, r in table(base / "evidence/columns/comparison.csv")
    }
    for _, r in table(base / "surfaces/index.tsv"):
        inputs["public", r["name"]] = r["input_sha256"]

    def direct(row):
        key = (row["family"], row["name"])
        if inputs.pop(key, None) != row["input_sha256"]:
            raise ValueError(f"invalid fixed comparison input {key}")
        return direct_scope(row)

    load("direct", "printed_candidate/results.tsv", "family name", direct)
    if inputs:
        raise ValueError("missing fixed comparison")
    load(
        "wire",
        "historical/results.csv",
        "group case",
        lambda r: "guard" if r["path"] == "guarded" else "historical",
    )
    load("model", "models/evidence/runs.tsv", "name", "native", variant="dx")
    load("plot", "contracts/plots.tsv", "case", "native", "profile", PROFILES)
    load("grid", "contracts/grids.tsv", "generator", "native", "flag", ("0", "1"))

    # The comparator sees corrupted reports produced by both sides. This tests the
    # measurement instrument, independent of the underlying field calculation.
    path = base / "evidence/study/challenges.csv"
    for n, r in table(path):
        if r["expected"] != r["observed"] or r["expected"] not in ("identity", "value"):
            raise ValueError(f"undetected report mutation at line {n}")
        add("mutation/" + r["mutation"], "comparator", path, n, r["profile"] + "/" + r["listing"])

    # Bind generated probes to the actual decks, including their reader-specific bytes.
    def generated(prefix, file, expected, scope, profile_column="profile"):
        path = base / file
        for n, r in table(path):
            key = r.get("case", r.get("name"))
            profile = r[profile_column]
            data = expected.pop((profile, key), None)
            if data is None or hashlib.sha256(data).hexdigest() != r["input_sha256"]:
                raise ValueError(f"input mismatch for {prefix}/{key} {profile}")
            add(f"{prefix}/{key}", scope(r) if callable(scope) else scope, path, n, profile)
        if expected:
            raise ValueError(f"missing {prefix} input {next(iter(expected))}")

    generated(
        "probe",
        "contracts/probes.tsv",
        {(p, k): deck(k, lines, p) for k, lines, _ in programs() for p in PROFILES},
        "native",
    )
    generated(
        "token",
        "grammar/results.tsv",
        {(p, k): data for p in READERS for k, data in trials(p)},
        "parser",
    )
    generated(
        "lex1981",
        "grammar/printed.tsv",
        {(p, k): d for p in fixed_grammar.PROFILES for k, d in fixed_grammar.decks()},
        "historical",
    )
    generated(
        "angle",
        "joins/ground.tsv",
        {(p, k): d for p in ground.PROFILES for k, d in ground.decks(p)},
        "parser",
        "program",
    )

    generated(
        "net",
        "lifetimes/reference.jsonl",
        {(p, k): lifetimes.deck(k) for k in lifetimes.CASES for p in ("nec", "nec2dx-bz")},
        "historical",
        "program",
    )
    generated(
        "ngf",
        "ngf/results.tsv",
        {(p, k): ngf.deck(k) for k in ngf.CASES for p in ("nec", "nec2dx-bz")},
        "historical",
        "program",
    )
    generated(
        "frozen",
        "frozen/results.tsv",
        {(p, k): frozen.deck(k) for p in frozen.PROGRAMS for k in frozen.CASES},
        "historical",
        "program",
    )
    generated(
        "patch_join",
        "patch_join/results.tsv",
        {(p, k): patch_join.deck(k) for p in patch_join.PROGRAMS for k in patch_join.CASES},
        "historical",
        "program",
    )
    generated(
        "impedance",
        "impedance/results.tsv",
        {(p, k): impedance.deck(k) for k in impedance.CASES for p in ("nec", "nec2dx-bz")},
        "historical",
        "program",
    )
    generated(
        "limit",
        "limits/results.tsv",
        {(p, k): limits.input_bytes(p, c) for p in limits.PROFILES for k, c in limits.cases(p)},
        lambda r: "guard" if r["outcome"] == "guarded" else "native",
        "program",
    )

    # Candidate checks use native traces as fixtures. Keep the two known unsupported
    # cases visible even though both have complete native traces.
    path = base / "sequences/reference.jsonl"
    seq = {probe.name: probe for probe in probes()}
    for n, r in table(path):
        if n == 1 and r["solver"] == "nec2dx":
            continue
        name = r["name"]
        probe = seq.pop(name, None)
        if probe is None:
            raise ValueError(f"unexpected sequence trace {name}")
        if (
            r["sequence"] != probe.sequence
            or r["input_sha256"] != hashlib.sha256(probe.deck).hexdigest()
        ):
            raise ValueError(f"sequence mismatch for {name}")
        scope = "declined" if name in ("near_with_kernel", "near_over_ground") else "events"
        add("seq/" + name, scope, path, n, "nec2dx")
    if seq:
        raise ValueError("missing sequence traces")

    # Resolve local test methods without importing Torch or loading native extensions.
    for suite in (
        "program",
        "compatibility",
        "boundaries",
        "listing",
        "limits",
        "printed_candidate",
        "impedance",
        "grammar_printed",
    ):
        path = root / "tests" / f"test_{suite}.py"
        for cls in ast.parse(path.read_bytes()).body:
            if isinstance(cls, ast.ClassDef):
                for fn in cls.body:
                    if isinstance(fn, ast.FunctionDef) and fn.name.startswith("test_"):
                        test = f"tests.test_{suite}.{cls.name}.{fn.name}"
                        add(f"test/{suite}/{fn.name[5:]}", "unit", path, fn.lineno, test)

    for kind, fields in FIELDS.items():
        if tuple(index["paper/" + kind]["lines"]) != fields:
            raise ValueError(f"changed field list for paper/{kind}")
    for key, item in index.items():
        if key.startswith("mutation/"):
            variants = {p + "/" + s for p in PROFILES for s in ("case.out", "candidate.out")}
            if set(item["lines"]) != variants:
                raise ValueError(f"missing or unexpected reports for {key}")
        if key.startswith("units/"):
            units = {"20", "21"} if key == "units/guide10" else {"11", "12", "13", "14"}
            if set(item["lines"]) != units:
                raise ValueError(f"missing or unexpected file units for {key}")
    return index


def crosswalk(requirements, links, index):
    """Reject stale, missing or ambiguous links before filtering or counting."""
    ids = [r["id"] for r in requirements]
    if not ids or len(ids) != len(set(ids)) or ids != [row["id"] for row in links]:
        raise ValueError("requirement ids must occur exactly once in contract order")
    resolved = []
    for requirement, row in zip(requirements, links, strict=True):
        name = row["id"]
        if tuple(row) != COLUMNS or any(not row[k].strip() or row[k] == "-" for k in COLUMNS[-2:]):
            raise ValueError(f"missing columns, observation or open check for {name}")
        witnesses = {k: ([] if row[k] == "-" else row[k].split()) for k in ROLES}
        keys = [w for refs in witnesses.values() for w in refs]
        if len(set(keys)) != len(keys) or any(not row[k].strip() for k in ROLES):
            raise ValueError(f"duplicate or empty evidence for {name}")
        missing = set(keys) - index.keys()
        if missing:
            raise ValueError(f"unresolved evidence for {name} {sorted(missing)}")
        if any(
            index[k]["scope"] in {"declined", "guard", "comparator"} for k in witnesses["positive"]
        ):
            raise ValueError(f"negative control listed as positive evidence for {name}")
        probes = {"probe/" + p for p in requirement["probes"].split() if p != "-"}
        if not probes.issubset(keys):
            raise ValueError(f"missing contract probe for {name} {sorted(probes-set(keys))}")
        scopes = sorted({index[k]["scope"] for k in keys})
        resolved.append(
            dict(
                requirement=requirement,
                witnesses=witnesses,
                scopes=scopes,
                observation=row["observation"],
                open_check=row["open_check"],
            )
        )
    return resolved


def read(root=ROOT):
    base = root / "compatibility"
    index = catalog(root)
    items = crosswalk(
        rows(base / "contracts/requirements.tsv"), rows(base / "coverage/crosswalk.tsv"), index
    )
    return items, index


def summarize(items):
    """Count requirements, never individual fields, links or profiles as tests."""
    roles = Counter(k for row in items for k in ROLES if row["witnesses"][k])
    scopes = Counter(s for row in items for s in row["scopes"])
    return dict(
        requirements=len(items),
        roles={k: roles[k] for k in ROLES},
        all_three=sum(all(r["witnesses"].values()) for r in items),
        scopes=dict(sorted(scopes.items())),
        native_only=sum(
            bool(r["scopes"]) and set(r["scopes"]) <= {"native", "historical"} for r in items
        ),
        no_links=[r["requirement"]["id"] for r in items if not r["scopes"]],
    )
