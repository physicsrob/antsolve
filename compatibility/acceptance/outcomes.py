"""Compare individual dev6 public results without changing any qualification vote."""

import csv
import json
from pathlib import Path

from ..fortran.pilot import listing_hash
from . import compare, qualify

DEV6 = Path(__file__).with_name("evidence") / "phase3" / "dev6"
MOXON = "xnec2c-71f582bacaccfa0f"
COASTAL = "fresh-9d773292e6918f6e"
TERMINAL = "fresh-8b95a9302c2f85e5"


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=qualify._unique)


def pairs(decision):
    results = {}
    ids = set()
    for model in decision["models"]:
        name = model["id"]
        if name in ids or not model["results"]:
            raise ValueError(f"duplicate or empty result for {name}")
        ids.add(name)
        for profile, result in model["results"].items():
            results[name, profile] = result
    return results


def _rejection(candidate, expected):
    # A diagnostic on the reference side prevents the scorer from reading
    # the candidate. Only the original, explicit rejection is acceptable.
    with (DEV6 / "first/failures.tsv").open(encoding="utf8", newline="") as f:
        (row,) = csv.DictReader(f, delimiter="\t")
    # The executable name changed. Require every byte of the original diagnostic.
    message = "antsolve:" + row["candidate_stderr"].removeprefix("nec-neo:")
    if (
        {p.name for p in candidate.iterdir()} != {"input.nec", "status", "stderr", "effects"}
        or any(p.is_symlink() for p in candidate.iterdir())
        or any((candidate / "effects").iterdir())
        or qualify._digest((candidate / "input.nec").read_bytes()) != expected["input_sha256"]
        or (candidate / "status").read_text().strip() != row["candidate_status"]
        or (candidate / "stderr").read_text() != message + "\n"
    ):
        raise ValueError("singular line must still be rejected with the dev6 diagnostic")


def coastal_reference(expected, profile, cache):
    # Keep both failed generator attempts in the assessment. Use the separate
    # study only to detect loss of a previously working candidate result.
    folder = cache / "phase3-coastal-study" / profile / "reference"
    ref, files = qualify._capture(folder, expected, profile)
    pins = read(DEV6 / "second/parity.json")["separate_coastal_study"][profile]
    if listing_hash(ref.decode("ascii")) != pins["reference_untimed"] or files:
        raise ValueError("coastal study reference changed")
    return ref


def _coastal(candidate, expected, profile, cache):
    ref = coastal_reference(expected, profile, cache)
    got, products = qualify._capture(candidate, expected, profile)
    check = compare(
        ref.decode("ascii"),
        got.decode("ascii"),
        deck=(candidate / "input.nec").read_bytes(),
        reference_files={},
        candidate_files=products,
    )
    if not check.passed:
        raise ValueError(f"separate coastal control failed: {check.note}")


def _terminal(before, now):
    # Bound only the single previously out-of-tolerance printed terminal.
    # A smaller error is progress. A pass still requires the normal limits.
    key = "terminal_impedance_ohm"
    old = before["discrepancies"][key]
    new = now.get("discrepancies", {}).get(key)
    if not (
        new
        and set(now["discrepancies"]) == {key}
        and now["note"] == key
        and all(now.get(layer) is True for layer in ("behavior", "layout", "effects"))
        and now["printed_fields"] == before["printed_fields"]
        and new["violations"] == 1
        and new["location"] == old["location"]
        and new["limit"] == old["limit"]
        and new["error"] <= old["error"]
    ):
        raise ValueError(f"terminal exception changed or worsened: {now.get('note')}")


def changes(baseline, current, output, cache):
    """Require the identical model/profile set. Never net gains against losses."""
    before, after = pairs(baseline), pairs(current)
    if before.keys() != after.keys():
        raise ValueError(f"model/profile set changed: {sorted(before.keys() ^ after.keys())}")
    models = {m["id"]: m for m in read(output / "selection.json")["models"]}
    changes = {"regressions": [], "improvements": [], "exceptions": []}
    for (name, profile), old in before.items():
        label = f"{name}/{profile}"
        now = after[name, profile]
        if now["passed"]:
            if not old["passed"]:
                changes["improvements"].append(label)
            continue
        if old["passed"]:
            changes["regressions"].append(f"{label} {now['note']}")
            continue
        candidate = output / "captures" / name / profile / "candidate"
        try:
            if (name, profile) == (TERMINAL, "free"):
                _terminal(old, now)
            elif now["note"] != old["note"]:
                raise ValueError(now["note"])
            elif (name, profile) == (MOXON, "free"):
                _rejection(candidate, models[name][profile])
            elif name == COASTAL:
                _coastal(candidate, models[name][profile], profile, cache)
            else:
                raise ValueError("unrecognized baseline exception")
        except (ValueError, OSError) as exc:
            changes["regressions"].append(f"{label} {exc}")
        else:
            changes["exceptions"].append(f"{label} {now['note']}")
    return changes
