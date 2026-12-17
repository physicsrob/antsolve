"""Register authenticated xnec2c inputs. This command runs no simulations.

With no output argument it reports only aggregate screening totals and the
digest of the candidate-independent plan. Supply a fresh private output
directory and a frozen wheel digest to write a qualification selection.
"""

import argparse
from dataclasses import dataclass
from decimal import Decimal
import json
from pathlib import Path
import re

from ..models import acquire, corpus
from . import qualify
from .reserve_cards import Inapplicable, calculation, fingerprints, serialize
from .reserve_checks import screen

HERE = Path(__file__).resolve().parent
SOURCES_SHA256 = "ab15a0106b3433b459cbff59f6c1edadea91bb50a50d64e8ba3fe5e5b2b9d819"
INVENTORY_SHA256 = "b1f9d2226bd2f8be9e411e5f8a201b34394f49800c65bb979aa1a3d8c08dbade"
# Covers the audit, ground requests and every selected input hash. The
# wheel and comparison policy are independently pinned at registration.
PLAN_SHA256 = "0a5b8ef67acb049d1e1c909160707b82c40a8740b3c1b9678a45a33b3ccaee34"


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("ascii")


def build_hashes(build_root):
    """Authenticate the actual reference executables, without invoking them."""
    hashes = {}
    for profile, folder, manifest, name in (
        ("fixed", "printed", "printed", "nec"),
        ("free", "reference", "fortran", "nec2dx"),
    ):
        pin = json.loads((HERE.parent / manifest / "build.json").read_bytes())["executables"][name]
        path = build_root / folder / name
        if not path.is_file() or corpus.sha(path.read_bytes()) != pin["sha256"]:
            raise ValueError(f"unverified {profile} reference executable")
        hashes[profile] = pin["sha256"]
    return hashes


def physical_key(rows):
    """Collapse changes limited to output requests or frequency sampling.

    RP mode stays in the key because it selects the propagation model.
    Angular sampling, print formats and requested output files are ignored.
    """
    omit = {"FR", "NE", "NH", "PT", "PQ", "PL", "XQ", "EN"}
    return corpus.fingerprint(
        (
            (c.code, Decimal(c.ints[0]))
            if c.code == "RP"
            else (c.code, *(Decimal(i) for i in c.ints), *c.reals)
        )
        for c in calculation(rows)
        if c.code not in omit
    )


def _features(rows):
    labels = set()
    count = 0
    for c in calculation(rows):
        if c.code in {"GE", "EN"}:
            continue
        labels.add(c.code)
        if c.code in {"GN", "LD", "RP", "EX"}:
            labels.add(f"{c.code}.{c.ints[0]}")
        if c.code == "EX":
            count += 1
        if c.code == "FR" and c.ints[1] > 1:
            labels.add("sweep")
    if count > 1:
        labels.add("multiple-sources")
    return sorted(labels)


@dataclass
class Plan:
    models: list
    audit: list
    ground: list
    decks: dict

    def digest(self):
        expected = {
            (m["id"], p): m[p]["input_sha256"]
            for m in self.models
            for p in qualify.PROFILES
            if "excluded" not in m[p]
        }
        if {key: corpus.sha(deck) for key, deck in self.decks.items()} != expected:
            raise ValueError("staged input differs from screened digest")
        return corpus.sha(encode(dict(models=self.models, audit=self.audit, ground=self.ground)))

    def summary(self):
        return dict(
            reviewed=len(self.audit),
            selected=len(self.models),
            families=len({m["family"] for m in self.models}),
            profiles={
                p: sum("excluded" not in m[p] for m in self.models) for p in qualify.PROFILES
            },
            pairs=len(self.decks),
            ground_tables=len(self.ground),
            plan_sha256=self.digest(),
        )


def register_model(plan, model_id, family, source, rows, details):
    """Retain every decision, including models inapplicable in both profiles."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", model_id):
        raise ValueError("unsafe selection identifier")
    if any(m["id"] == model_id for m in plan.audit):
        raise ValueError("duplicate selection identifier")
    item = dict(id=model_id, family=family, source=source, features=_features(rows))
    audit = dict(**item, **details, **fingerprints(rows), physical=physical_key(rows))
    selected = False
    for p in qualify.PROFILES:
        result = screen(rows, p)
        reasons = list(result.reasons)
        record = dict(sizes=result.sizes, exclusions=reasons)
        try:
            data, recipe = serialize(rows, p)
            record.update(input_sha256=corpus.sha(data), serialization=recipe)
        except Inapplicable as exc:
            reasons.append(str(exc))
        audit[p] = record
        if reasons:
            item[p] = dict(excluded=". ".join(reasons))
        else:
            item[p] = dict(input_sha256=record["input_sha256"], serialization=recipe, effects=[])
            plan.decks[model_id, p] = data
            if result.ground is not None:
                plan.ground.append(dict(id=model_id, profile=p, **result.ground))
            selected = True
    audit["selected"] = selected
    plan.audit.append(audit)
    if selected:
        plan.models.append(item)


def _independence(plan):
    """Keep variants together and reject reused calculations before selection."""
    unique = set()
    families = {}
    known = set()
    for path in [*corpus.baseline(), *sorted((corpus.HERE / "free").glob("*.nec"))]:
        rows = corpus.records(path.read_bytes())
        known.update(fingerprints(rows).values())
        known.add(physical_key(rows))
    for record in plan.audit:
        if any(record[key] in known for key in ("records", "physical", "geometry")):
            raise ValueError("development overlap needs independent review")
        if record["physical"] in unique:
            raise ValueError("duplicate calculation needs independent review")
        unique.add(record["physical"])
        if families.setdefault(record["geometry"], record["family"]) != record["family"]:
            raise ValueError("identical geometries split across families")


def prepare(sources):
    for path, expected in (("external.tsv", INVENTORY_SHA256), ("sources.tsv", SOURCES_SHA256)):
        if corpus.sha((corpus.HERE / path).read_bytes()) != expected:
            raise ValueError("source inventory changed")
    package = next(r for r in corpus.table("sources.tsv") if r["source"] == "xnec2c")
    archive = acquire.external(sources)
    plan = Plan([], [], [], {})
    for row in sorted(corpus.table("external.tsv"), key=lambda r: r["input_sha256"]):
        name = row["name"] + ".nec"
        data = archive[name]
        rows = corpus.records(data)
        details = dict(
            member="usr/share/doc/xnec2c/examples/" + name,
            package_sha256=package["sha256"],
            original_sha256=corpus.sha(data),
            records_sha256=row["records_sha256"],
            csv_sha256=row["csv_sha256"],
            reuse=package["reuse"],
            credit=package["credit"],
            host_directives=[
                dict(index=k, code=r[0], values=list(map(str, r[1:])))
                for k, r in enumerate(rows, 1)
                if r[0] == "ZO"
            ],
        )
        key = "xnec2c-" + row["input_sha256"][:16]
        register_model(plan, key, "xnec2c-" + row["family"], package["url"], rows, details)
    _independence(plan)
    return plan


def selection(plan, builds, candidate_sha256):
    """Bind the screened input hashes to the installed wheel and reviewed criteria."""
    if not re.fullmatch(r"[0-9a-f]{64}", candidate_sha256):
        raise ValueError("expected a lowercase SHA-256 of the frozen wheel")
    data = encode(
        dict(
            builds=dict(**builds, candidate=candidate_sha256),
            criteria_sha256=corpus.sha((HERE / "criteria.md").read_bytes()),
            models=plan.models,
        )
    )
    qualify.register(data)
    return data


def stage(plan, output, builds, candidate_sha256, *, expected):
    """Publish only the screened inputs under a fresh, private .build directory."""
    if plan.digest() != expected:
        raise ValueError("selection differs from its independent input lock")
    if ".build" not in output.resolve().parent.parts:
        raise ValueError("private inputs require an output path below .build")
    data = selection(plan, builds, candidate_sha256)
    output.mkdir(mode=0o700, parents=True)
    for (model, profile), deck in plan.decks.items():
        folder = output / "inputs" / model / profile
        folder.mkdir(parents=True)
        path = folder / "input.nec"
        path.write_bytes(deck)
        if path.read_bytes() != deck:
            raise ValueError("staged bytes differ from the approved input")
    (output / "audit.json").write_bytes(encode(plan.audit))
    (output / "ground.json").write_bytes(encode(plan.ground))
    (output / "selection.json").write_bytes(data)
    return corpus.sha(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(".build/model-sources"))
    parser.add_argument("--build-root", type=Path, default=Path(".build"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--candidate-sha256")
    args = parser.parse_args()
    if bool(args.output) != bool(args.candidate_sha256):
        parser.error("supply --output and --candidate-sha256 together at freeze")
    builds = build_hashes(args.build_root)
    plan = prepare(args.sources)
    if plan.digest() != PLAN_SHA256:
        raise ValueError("screened model selection changed")
    summary = plan.summary()
    if args.output:
        summary["selection_sha256"] = stage(
            plan, args.output, builds, args.candidate_sha256, expected=PLAN_SHA256
        )
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
