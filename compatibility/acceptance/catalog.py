"""Screen a sealed supplementary public catalog, without running either solver.

The private index enumerates every source member and its selection decision.
Only the aggregate lock, counts and generic reader live in the review tree.
"""

import argparse
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

from ..models import corpus
from . import qualify, reserve
from .reserve_cards import calculation

INDEX_SHA256 = "b95164375a5f6069d5e51bfc5ccc74425de2ba50e6855e5044a313da92586487"
PLAN_SHA256 = "6ff9c9fbf8eb8d6190993161fcd507e97597cdb899298c6ae5bc3909ae4f732e"
COMBINED_SHA256 = "dbea0ca55910ae83dfb5296d30a29d3917c36ca77ac23de21e46ff6246e53ea6"


def _index(path):
    raw = path.read_bytes()
    if corpus.sha(raw) != INDEX_SHA256:
        raise ValueError("supplementary source index fingerprint differs")
    index = json.loads(raw)
    if index["format"] != 1:
        raise ValueError("unsupported catalog format")
    return index


def _url(source, item, *, raw=False):
    base = f"{source['project']}/"
    base = (
        "https://raw.githubusercontent.com/" + base
        if raw
        else "https://github.com/" + base + "blob/"
    )
    return base + source["commit"] + "/" + quote(item["path"])


def _check(item, data):
    if len(data) != item["bytes"] or corpus.sha(data) != item["sha256"]:
        raise ValueError("public object length or SHA-256 mismatch")
    # A second check binds each download to its member in the Git tree.
    header = f"blob {len(data)}\0".encode("ascii")
    if hashlib.sha1(header + data, usedforsecurity=False).hexdigest() != item["blob"]:
        raise ValueError("public Git blob identity differs")
    return data


def fetch(index_path, sources):
    """After disclosure, reproduce the cache from the pinned public origins."""
    index = _index(index_path)
    if ".build" not in sources.resolve().parent.parts:
        raise ValueError("catalog downloads need a private directory below .build")
    sources.mkdir(mode=0o700, parents=True)
    objects = sources / "objects"
    objects.mkdir()
    for source in index["sources"]:
        for item in (*source["notices"], *source["members"]):
            if "omit" in item:
                continue
            with urlopen(_url(source, item, raw=True), timeout=30) as response:
                data = response.read(item["bytes"] + 1)
            (objects / item["sha256"]).write_bytes(_check(item, data))
    (sources / "index.json").write_bytes(index_path.read_bytes())


def _wire_shape(rows):
    """Catch scaled, rotated or resegmented copies of direct wire layouts.

    Compare the multiset of endpoint distances and wire dimensions normalized
    to the longest wire. Wire order, tags, orientation and units drop out.
    This extra check is confined to small explicit wire lists.
    """
    if any(row[0] in corpus.GEOMETRY - {"GE", "GW", "GS"} for row in rows):
        return None
    wires = [tuple(map(float, row[3:10])) for row in rows if row[0] == "GW"]
    if not 0 < len(wires) <= 100:
        return None
    lengths = [math.dist(w[:3], w[3:6]) for w in wires]
    if min(lengths) <= 0:
        raise ValueError("invalid direct wire length")
    scale = max(lengths)
    dimensions = sorted(
        (round(d / scale, 6), round(w[6] / d, 6)) for d, w in zip(lengths, wires, strict=True)
    )
    endpoints = [p for w in wires for p in (w[:3], w[3:6])]
    distances = sorted(round(math.dist(a, b) / scale, 6) for a, b in combinations(endpoints, 2))
    return corpus.sha(reserve.encode([dimensions, distances]))


def _baseline_shapes():
    paths = [*corpus.baseline(), *sorted((corpus.HERE / "free").glob("*.nec"))]
    return {_wire_shape(corpus.records(path.read_bytes())) for path in paths} - {None}


def _review(rows):
    """Keep the screening scope narrower than arbitrary input translation."""
    cards = calculation(rows)
    if len(cards) != len(rows):
        raise ValueError("host directives are outside the supplementary catalog")
    # The selected GN 2 jobs use elevated straight wires, without buried
    # conductors or a transformation that could change a wire's height.
    if any(c.code == "GN" and c.ints[0] == 2 for c in cards):
        for c in cards:
            if c.code in corpus.GEOMETRY - {"GW", "GE"} or (
                c.code == "GW" and min(c.reals[2], c.reals[5]) <= 0
            ):
                raise ValueError("unreviewed Sommerfeld geometry")


def prepare(sources: Path) -> reserve.Plan:
    """Reconstruct the locked shortlist from authenticated local objects."""
    index = _index(sources / "index.json")
    plan = reserve.Plan([], [], [], {})
    shapes = _baseline_shapes()
    prior = index["prior"]
    forbidden = set(prior["records"]) | set(prior["geometry"])
    families = set()
    known_bytes = qualify._development_hashes()

    def load(item):
        return _check(item, (sources / "objects" / item["sha256"]).read_bytes())

    for source in index["sources"]:
        for notice in source["notices"]:
            load(notice)
        for item in source["members"]:
            if "omit" in item:
                continue
            family = item["family"]
            if family in families:
                raise ValueError("repeated supplementary design family")
            families.add(family)
            data = load(item)
            if item["sha256"] in known_bytes:
                raise ValueError("supplementary input matches development bytes")
            # Treat CM/CE as opaque title bytes. The raw object remains
            # authenticated even when a comment uses non-ASCII text.
            numeric = b"\n".join(
                line
                for line in data.splitlines()
                if line.strip() and line[:2] not in (b"CM", b"CE")
            )
            rows = corpus.records(numeric)
            _review(rows)
            shape = _wire_shape(rows)
            if shape is not None:
                if shape in shapes:
                    raise ValueError("reused scaled wire layout")
                shapes.add(shape)
            details = dict(
                index_sha256=INDEX_SHA256,
                original_sha256=item["sha256"],
                git_blob=item["blob"],
                member=item["path"],
                credit=source["credit"],
                reuse=source["license"],
                review=item["review"],
                shape=shape,
            )
            key = "catalog-" + item["sha256"][:16]
            reserve.register_model(
                plan, key, "catalog-" + family, _url(source, item), rows, details
            )
            audit = plan.audit[-1]
            if {audit["geometry"], audit["records"]} & forbidden:
                raise ValueError("overlap with the primary reserve")
    reserve._independence(plan)
    if any(corpus.sha(data) in known_bytes for data in plan.decks.values()):
        raise ValueError("serialized input matches development bytes")
    if plan.digest() != PLAN_SHA256:
        raise ValueError("supplementary model selection changed")
    return plan


def combine(primary: reserve.Plan, extra: reserve.Plan) -> reserve.Plan:
    """At registration, check both locks and reject overlap before joining."""
    if primary.digest() != reserve.PLAN_SHA256 or extra.digest() != PLAN_SHA256:
        raise ValueError("unrecognized input plan")
    for field in ("id", "records", "geometry", "physical"):
        occupied = {item[field] for item in primary.audit}
        if any(item[field] in occupied for item in extra.audit):
            raise ValueError(f"overlapping {field} in qualification plans")
    # Every eligible primary model has a free serialization under this
    # lock. Decode only in memory, without printing the held-back inputs.
    occupied = {
        _wire_shape(corpus.records(data))
        for (_, profile), data in primary.decks.items()
        if profile == "free"
    } - {None}
    if any(item["shape"] in occupied for item in extra.audit):
        raise ValueError("overlapping scaled layout in qualification plans")
    combined = reserve.Plan(
        primary.models + extra.models,
        primary.audit + extra.audit,
        primary.ground + extra.ground,
        primary.decks | extra.decks,
    )
    if combined.digest() != COMBINED_SHA256:
        raise ValueError("combined model selection changed")
    return combined


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sources",
        type=Path,
        default=Path(".build/phase3-sources"),
        help="Private object cache and sealed index",
    )
    parser.add_argument(
        "--fetch-index",
        type=Path,
        help="Fetch pinned objects into a fresh cache from the disclosed index",
    )
    parser.add_argument(
        "--primary-sources",
        type=Path,
        help="Include the approved primary reserve from this source directory",
    )
    parser.add_argument("--build-root", type=Path, default=Path(".build"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--candidate-sha256")
    args = parser.parse_args()
    if bool(args.output) != bool(args.candidate_sha256):
        parser.error("supply --output and --candidate-sha256 together at freeze")
    if args.fetch_index:
        fetch(args.fetch_index, args.sources)
    plan = prepare(args.sources)
    expected = PLAN_SHA256
    if args.primary_sources:
        plan = combine(reserve.prepare(args.primary_sources), plan)
        expected = COMBINED_SHA256
    summary = plan.summary()
    if args.output:
        summary["selection_sha256"] = reserve.stage(
            plan,
            args.output,
            reserve.build_hashes(args.build_root),
            args.candidate_sha256,
            expected=expected,
        )
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
