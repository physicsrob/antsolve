"""Register a second blind public selection without running any simulation.

Source data, notices and the member-level review remain private until freeze.
Reconstruct the earlier selection from its input caches to test independence.
No candidate code or assessment outputs are read.
"""

import argparse
from dataclasses import replace
from itertools import combinations
import json
import math
from pathlib import Path
import re
from urllib.parse import quote
from urllib.request import urlopen

from ..models import acquire, corpus
from . import catalog, qualify, reserve, reserve_geometry
from .reserve_cards import GEOMETRY, Inapplicable, calculation, fingerprints

INDEX_SHA256 = "b5f9f1004fd3d3e6411128ef02d03301e9891a596327bc8aef9e62516b693ec9"
PLAN_SHA256 = "d64633e5ce9b305fa0192aa822c71040afe07adeebe80bfc43bd0cca04164844"


def _index(path):
    raw = path.read_bytes()
    if corpus.sha(raw) != INDEX_SHA256:
        raise ValueError("fresh source index fingerprint differs")
    index = json.loads(raw, object_pairs_hook=qualify._unique)
    if index["format"] != 2 or index["prior_plan"] != catalog.COMBINED_SHA256:
        raise ValueError("unknown index version or previous assessment")
    return index


def _objects(source):
    """Omitted members are documented by path, blob digest and decision."""
    if not source["notices"] or not source["credit"] or not source["license"]:
        raise ValueError("missing reuse or attribution evidence")
    if not re.fullmatch("[a-f0-9]{40}", source["commit"]):
        raise ValueError("source must reference an immutable commit")
    scope = re.compile(source["inventory"])
    paths = set()
    yield from source["notices"]
    for item in source["members"]:
        if not scope.search(item["path"]) or item["path"] in paths:
            raise ValueError("duplicate or out-of-scope inventory entry")
        paths.add(item["path"])
        if not re.fullmatch("[a-f0-9]{40}", item["blob"]) or item["bytes"] <= 0:
            raise ValueError("missing inventory identity")
        if "omit" not in item:
            yield item
        elif not item["omit"]:
            raise ValueError("missing omission reason")


def _url(source, item, *, raw=False):
    """Return the pinned citation or raw object URL for either forge."""
    if "gitlab_id" not in source:
        return catalog._url(source, item, raw=raw)
    commit, path = source["commit"], item["path"]
    if raw:
        return (
            f"https://gitlab.com/api/v4/projects/{source['gitlab_id']}/repository/files/"
            f"{quote(path, safe='')}/raw?ref={commit}"
        )
    return f"https://gitlab.com/{source['project']}/-/blob/{commit}/{quote(path)}"


def fetch(index_path, sources):
    """After disclosure, recreate the private object cache from pinned URLs."""
    index = _index(index_path)
    if ".build" not in sources.resolve().parent.parts:
        raise ValueError("downloads require a private directory below .build")
    sources.mkdir(mode=0o700, parents=True)
    objects = sources / "objects"
    objects.mkdir()
    for source in index["sources"]:
        for item in _objects(source):
            with urlopen(_url(source, item, raw=True), timeout=30) as response:
                data = response.read(item["bytes"] + 1)
            (objects / item["sha256"]).write_bytes(catalog._check(item, data))
    (sources / "index.json").write_bytes(index_path.read_bytes())


def _layout(rows):
    """Compare transformed straight wires without relying on tags or thickness.

    Keep a single segment per wire and expand copies and transformations.
    A multiset of relative wire lengths and endpoint distances is unchanged
    by resegmentation, reordering, uniform scaling, rotation or reflection.
    A lone wire has no relative dimensions, so it needs the separate radius
    check in catalog._wire_shape and manual design review.
    """
    cards = [c for c in calculation(rows) if c.code in GEOMETRY - {"GE"}]
    if any(c.code not in {"GW", "GS", "GM", "GX", "GR"} for c in cards):
        return None
    cards = [replace(c, ints=(c.ints[0], 1)) if c.code == "GW" else c for c in cards]
    try:
        wires, _ = reserve_geometry._expand(cards, fixed=False)
    except Inapplicable:
        return None
    if not 2 <= len(wires) <= 200:
        return None
    lengths = [math.dist(a, b) for _, a, b in wires]
    scale = max(lengths)
    endpoints = [p for _, a, b in wires for p in (a, b)]
    distances = sorted(round(math.dist(a, b) / scale, 5) for a, b in combinations(endpoints, 2))
    relative = sorted(round(d / scale, 5) for d in lengths)
    return corpus.sha(reserve.encode([relative, distances]))


def _jobs(rows):
    """Identity checks include each earlier job in an NX chain."""
    start = 0
    for pos, row in enumerate(rows):
        if row[0] in {"NX", "EN"}:
            # The normalized terminator exists only for identity comparison.
            # No prior job is re-serialized or executed.
            yield [*rows[start:pos], ("EN",)]
            start = pos + 1


def _history(primary_sources, catalog_sources):
    """Reconstruct the prior lock from inputs only, including profile exclusions."""
    old = catalog.combine(reserve.prepare(primary_sources), catalog.prepare(catalog_sources))
    known = set(qualify._development_hashes())
    # The old supplemental index also lists source members that were
    # omitted before screening. No rejected public bytes are downloaded.
    inventory = catalog._index(catalog_sources / "index.json")
    known.update(item["blob"] for src in inventory["sources"] for item in src["members"])
    for row in old.audit:
        known.update(row[k] for k in ("original_sha256", "records", "geometry", "physical"))
    known.update(corpus.sha(data) for data in old.decks.values())

    # Every previously eligible input has a free serialization. For the
    # few primary files excluded on both profiles, retain geometry identity
    # directly from the authenticated package.
    missing = [row for row in old.audit if (row["id"], "free") not in old.decks]
    paths = [*corpus.baseline(), *sorted((corpus.HERE / "free").glob("*.nec"))]
    datasets = [p.read_bytes() for p in paths]
    datasets += [deck for (_, p), deck in old.decks.items() if p == "free"]
    if missing:
        archive = acquire.external(primary_sources)
        datasets += [archive[Path(row["member"]).name] for row in missing]
    for data in datasets:
        known.add(corpus.sha(data))
        for rows in _jobs(corpus.records(data)):
            known.update(fingerprints(rows).values())
            known.update((reserve.physical_key(rows), catalog._wire_shape(rows), _layout(rows)))
    return known - {None}


def _records(data):
    """Only comments and blank lines are opaque to the numeric reader."""
    numeric = b"\n".join(
        line for line in data.splitlines() if line.strip() and line[:2] not in (b"CM", b"CE")
    )
    rows = corpus.records(numeric)
    catalog._review(rows)
    # Some native requests solve immediately even without a drive. This
    # study covers only voltage-driven runs, throughout the whole program.
    driven = False
    for code, *_ in rows:
        if code == "EX":
            driven = True
        if code in {"NE", "NH", "RP", "XQ"} and not driven:
            raise ValueError("request precedes voltage drive")
    return rows


def _bounds(audit):
    """Keep whole programs within the independently reviewed workload."""
    for profile in qualify.PROFILES:
        record = audit[profile]
        if record["exclusions"]:
            continue
        sizes = record["sizes"]
        if (
            sizes["equations"] > 1536
            or sizes["frequency_visits"] * sizes["equations"] ** 2 > 2**23
            or sizes["frequency_visits"] > 256
            or sizes["observation_bound"] > 250000
        ):
            raise ValueError("workload exceeds static bounds")


def _review(sources, index, known):
    known = set(known)
    designs = set()
    plan = reserve.Plan([], [], [], {})
    for source in index["sources"]:
        for item in _objects(source):
            data = (sources / "objects" / item["sha256"]).read_bytes()
            catalog._check(item, data)
            if item in source["notices"]:
                continue
            family = item["family"]
            design = item["design"]
            if not design or not family or design in designs or not item["review"]:
                raise ValueError("repeated or unreviewed design")
            designs.add(design)
            rows = _records(data)
            details = dict(
                index_sha256=INDEX_SHA256,
                original_sha256=item["sha256"],
                git_blob=item["blob"],
                member=item["path"],
                credit=source["credit"],
                reuse=source["license"],
                review=item["review"],
                design=design,
                comments="CM/CE records at any position and empty lines replaced by a common title",
                shape=catalog._wire_shape(rows),
                layout=_layout(rows),
            )
            key = "fresh-" + item["sha256"][:16]
            reserve.register_model(plan, key, "fresh-" + family, _url(source, item), rows, details)
            audit = plan.audit[-1]
            if not audit["selected"]:
                raise ValueError("no eligible historical profile for retained design")
            _bounds(audit)
            fields = (
                "original_sha256",
                "git_blob",
                "records",
                "geometry",
                "physical",
                "shape",
                "layout",
            )
            keys = {audit[f] for f in fields} - {None}
            keys.update(
                audit[p]["input_sha256"] for p in qualify.PROFILES if "input_sha256" in audit[p]
            )
            if keys & known:
                raise ValueError("fresh selection overlaps an earlier design")
            known.update(keys)
    reserve._independence(plan)
    return plan


def prepare(sources, primary_sources, catalog_sources):
    """Verify all public bytes and the prior lock before returning a plan."""
    index = _index(sources / "index.json")
    plan = _review(sources, index, _history(primary_sources, catalog_sources))
    if plan.digest() != PLAN_SHA256:
        raise ValueError("fresh model selection changed")
    return plan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(".build/phase3-fresh"))
    parser.add_argument("--primary-sources", type=Path, default=Path(".build/model-sources"))
    parser.add_argument("--catalog-sources", type=Path, default=Path(".build/phase3-sources"))
    parser.add_argument("--fetch-index", type=Path)
    parser.add_argument("--build-root", type=Path, default=Path(".build"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--candidate-sha256")
    args = parser.parse_args()
    if bool(args.output) != bool(args.candidate_sha256):
        parser.error("supply --output and --candidate-sha256 together at freeze")
    if args.fetch_index:
        fetch(args.fetch_index, args.sources)
    plan = prepare(args.sources, args.primary_sources, args.catalog_sources)
    summary = plan.summary()
    if args.output:
        summary["selection_sha256"] = reserve.stage(
            plan,
            args.output,
            reserve.build_hashes(args.build_root),
            args.candidate_sha256,
            expected=PLAN_SHA256,
        )
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
