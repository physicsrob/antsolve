"""Register a public model selection or score one trusted archive of paired reports.

This module does not execute decks or discover models. Registration reads
only the manifest, the approved rules and the historical development hashes.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

from .compare import compare

HERE = Path(__file__).resolve().parent
PROFILES = ("fixed", "free")


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _unique(pairs):
    fields = dict(pairs)
    if len(fields) != len(pairs):
        raise ValueError("duplicate JSON key")
    return fields


def _keys(obj, names):
    if not isinstance(obj, dict) or set(obj) != set(names):
        raise ValueError(f"expected keys {', '.join(names)}")


def _value(value, pattern=r"[^\r\n]+"):
    if not isinstance(value, str) or not value.strip() or not re.fullmatch(pattern, value):
        raise ValueError(f"invalid registration value {value!r}")
    return value


def _name(value):
    return _value(value, r"[A-Za-z0-9][A-Za-z0-9._-]*")


def _names(values):
    if not isinstance(values, list) or len(set(map(_name, values))) != len(values):
        raise ValueError("expected distinct names")


def _development_hashes():
    seen = set()
    for suite in ("inventory", "smoke", "variants"):
        with (HERE / "evidence" / suite / "scorecard.tsv").open(encoding="utf-8") as stream:
            seen.update(row["input_sha256"] for row in csv.DictReader(stream, delimiter="\t"))
    return seen


def register(data):
    """Check the exact selection bytes without opening the selected models."""
    doc = json.loads(data, object_pairs_hook=_unique)
    _keys(doc, ("builds", "criteria_sha256", "models"))
    _keys(doc["builds"], ("candidate", *PROFILES))
    for sha in doc["builds"].values():
        _value(sha, r"[0-9a-f]{64}")
    if doc["criteria_sha256"] != _digest((HERE / "criteria.md").read_bytes()):
        raise ValueError("comparison criteria have changed")
    if not isinstance(doc["models"], list) or not doc["models"]:
        raise ValueError("empty model selection")
    known = _development_hashes()
    used = {}
    ids = set()
    for item in doc["models"]:
        _keys(item, ("id", "family", "source", "features", *PROFILES))
        model = _name(item["id"])
        if model in ids:
            raise ValueError(f"duplicate model {model}")
        ids.add(model)
        _value(item["source"])
        _value(item["family"])
        _names(item["features"])
        if not item["features"]:
            raise ValueError(f"no features recorded for {model}")
        required = 0
        for profile in PROFILES:
            record = item[profile]
            if isinstance(record, dict) and "excluded" in record:
                _keys(record, ("excluded",))
                _value(record["excluded"])
                continue
            _keys(record, ("input_sha256", "serialization", "effects"))
            sha = _value(record["input_sha256"], r"[0-9a-f]{64}")
            _value(record["serialization"])
            _names(record["effects"])
            if sha in known:
                raise ValueError(f"{model} reuses a development deck")
            if used.setdefault(sha, model) != model:
                raise ValueError(f"{model} duplicates input from {used[sha]}")
            required += 1
        if not required:
            raise ValueError(f"no applicable profile for {model}")
    return doc


def _capture(folder, expected, profile):
    """Read a completed run. Missing records are failures, even on both sides."""
    members = {"input.nec", "listing.out", "status", "stderr", "effects"}
    if any(p.name not in members or p.is_symlink() for p in folder.iterdir()):
        raise ValueError("unexpected capture member")
    if _digest((folder / "input.nec").read_bytes()) != expected["input_sha256"]:
        raise ValueError("input differs from registration")
    status = (folder / "status").read_text("ascii").strip()
    if status != "0":
        raise ValueError(f"unclean exit ({status})")
    if (folder / "stderr").read_bytes():
        raise ValueError("diagnostics on stderr")
    effects = folder / "effects"
    files = {}
    if effects.exists():
        for path in effects.iterdir():
            if path.is_symlink() or not path.is_file():
                raise ValueError("unexpected external output type")
            files[path.name] = path.read_bytes()
    listing = (folder / "listing.out").read_bytes()
    border = b" " * 33 + b"*" * (36 if profile == "fixed" else 45)
    if listing.splitlines()[4:5] != [border]:
        raise ValueError("wrong native report profile")
    return listing, files


def _decision(directory, expected):
    try:
        if directory.is_symlink() or any(
            p.is_symlink() or p.name not in ("reference", "candidate") for p in directory.iterdir()
        ):
            raise ValueError("unexpected entry in paired capture")
        captures = []
        for side in ("reference", "candidate"):
            try:
                captures.append(_capture(directory / side, expected, directory.name))
            except (OSError, ValueError) as exc:
                error = exc.strerror if isinstance(exc, OSError) else str(exc)
                return dict(passed=False, note=f"{side} capture: {error}")
        (ref, reference_files), (got, candidate_files) = captures
        result = compare(
            ref.decode("ascii"),
            got.decode("ascii"),
            reference_files=reference_files,
            candidate_files=candidate_files,
            deck=(directory / "reference" / "input.nec").read_bytes(),
        )
        expected_files = set(expected["effects"])
        matching = set(reference_files) == set(candidate_files) == expected_files
        effects = (not expected_files or result.effects) if matching else False
        note = result.note
        if not matching:
            note = " | ".join(filter(None, (note, "external files differ from registration")))
        return dict(
            passed=result.passed and effects is True,
            behavior=result.behavior,
            numerical=result.numerical,
            layout=result.layout,
            effects=effects,
            note=note,
            printed_fields=result.printed_fields,
            changed_fields=result.different_fields,
            gain_floor_changes=result.changed_gain_floors,
            discrepancies={
                name: vars(worst) for name, worst in result.worst.items() if worst.violations
            },
            reference_sha256=_digest(ref),
            candidate_sha256=_digest(got),
        )
    except (OSError, ValueError) as exc:
        return dict(passed=False, note=str(exc))


def _count(values):
    return dict(passed=sum(values), models=len(values))


def summarize(models):
    """Count each model once, with no rounding at the threshold."""
    groups = {key: {} for key in ("profile", "family", "source", "feature")}
    decisions = []
    for row in models:
        outcomes = row["results"]
        passed = bool(outcomes) and all(value["passed"] is True for value in outcomes.values())
        decisions.append(passed)
        for profile, outcome in outcomes.items():
            groups["profile"].setdefault(profile, []).append(outcome["passed"] is True)
        for key in ("family", "source"):
            groups[key].setdefault(row[key], []).append(passed)
        for feature in row["features"]:
            groups["feature"].setdefault(feature, []).append(passed)
    if not decisions:
        raise ValueError("empty model selection")
    return dict(
        **_count(decisions),
        meets_99_percent=100 * sum(decisions) >= 99 * len(decisions),
        **{kind: {label: _count(v) for label, v in rows.items()} for kind, rows in groups.items()},
    )


def score(data, digest, archive):
    """Verify frozen registration and a single capture, then recompute every layer."""
    if digest != _digest(data):
        raise ValueError("selection differs from frozen SHA-256")
    doc = register(data)
    run = json.loads((archive / "run.json").read_bytes(), object_pairs_hook=_unique)
    _keys(run, ("id", "selection_sha256", "builds"))
    _name(run["id"])
    if run["selection_sha256"] != digest or run["builds"] != doc["builds"]:
        raise ValueError("run does not match frozen selection and builds")
    records = []
    allowed = {(m["id"], p) for m in doc["models"] for p in PROFILES if "excluded" not in m[p]}
    root = archive / "captures"
    registered = {model for model, _ in allowed}
    if root.is_symlink():
        raise ValueError("unexpected capture link")
    if root.exists():
        for folder in root.iterdir():
            if folder.is_symlink() or folder.name not in registered or not folder.is_dir():
                raise ValueError("unregistered model in capture")
            for pair in folder.iterdir():
                if (folder.name, pair.name) not in allowed:
                    raise ValueError("unregistered profile in capture")
    for item in doc["models"]:
        record = {k: item[k] for k in ("id", "family", "source", "features")}
        record["results"] = {
            p: _decision(root / item["id"] / p, item[p])
            for p in PROFILES
            if (item["id"], p) in allowed
        }
        records.append(record)
    return {"run": run, "summary": summarize(records), "models": records}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument(
        "--archive", type=Path, help="one trusted run directory with paired captures"
    )
    parser.add_argument("--digest", help="previously published SHA-256 of the selection")
    args = parser.parse_args(argv)
    if bool(args.archive) != bool(args.digest):
        parser.error("scoring requires both --archive and --digest")
    try:
        data = args.manifest.read_bytes()
        if not args.archive:
            doc = register(data)
            print(json.dumps(dict(selection_sha256=_digest(data), models=len(doc["models"]))))
            return 0
        result = score(data, args.digest, args.archive)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, sort_keys=True))
    return int(not result["summary"]["meets_99_percent"])


if __name__ == "__main__":
    raise SystemExit(main())
