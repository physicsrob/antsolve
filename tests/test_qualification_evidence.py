"""Check published results without access to private captures or a Fortran build."""

import hashlib
import json
import unittest

from compatibility.acceptance import catalog, fresh, qualify, reserve

EVIDENCE = qualify.HERE / "evidence" / "phase3"
FIRST = EVIDENCE / "qualification"
SECOND = EVIDENCE / "fresh"


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=qualify._unique)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class PublishedEvidence(unittest.TestCase):
    def check_selection(self, root, expected_plan, expected_digest):
        manifest = root / "selection.json"
        self.assertEqual(digest(manifest), expected_digest)
        doc = qualify.register(manifest.read_bytes())
        models = doc["models"]
        audit = read(root / "audit.json")
        ground = read(root / "ground.json")
        plan = reserve.encode(dict(models=models, audit=audit, ground=ground))
        self.assertEqual(hashlib.sha256(plan).hexdigest(), expected_plan)
        selected = [r for r in audit if r["selected"]]
        self.assertEqual([r["id"] for r in selected], [m["id"] for m in models])
        self.assertEqual(len({r["id"] for r in audit}), len(audit))
        for entry in audit:
            self.assertEqual(
                entry["selected"], any(not entry[p]["exclusions"] for p in qualify.PROFILES)
            )
        pairs = set()
        counts = dict.fromkeys(qualify.PROFILES, 0)
        for entry, model in zip(selected, models, strict=True):
            for k in ("id", "source", "family", "features"):
                self.assertEqual(entry[k], model[k])
            for p in qualify.PROFILES:
                reasons = entry[p]["exclusions"]
                if reasons:
                    self.assertEqual(model[p], {"excluded": ". ".join(reasons)})
                else:
                    for k in ("input_sha256", "serialization"):
                        self.assertEqual(entry[p][k], model[p][k])
                    pairs.add(f"{model['id']}/{p}")
                    counts[p] += 1
        required = {f"{r['id']}/{r['profile']}" for r in ground}
        self.assertTrue(required <= pairs)
        self.assertEqual(len(required), len(ground))
        self.assertEqual(
            read(root / "plan.json"),
            dict(
                reviewed=len(audit),
                selected=len(selected),
                families=len({m["family"] for m in models}),
                profiles=counts,
                pairs=len(pairs),
                ground_tables=len(ground),
                plan_sha256=expected_plan,
                selection_sha256=expected_digest,
            ),
        )
        references = read(root / "references.json")
        self.assertEqual(references["selection_sha256"], expected_digest)
        self.assertEqual(set(references["references"]), pairs)
        for sha in references["references"].values():
            self.assertRegex(sha, r"^[0-9a-f]{64}$")

    def check_decision(self, root, file, passes):
        manifest = root / "selection.json"
        doc = qualify.register(manifest.read_bytes())
        decision = read(root / file)
        run = read(root / "run.json")
        self.assertEqual(run, decision["run"])
        self.assertEqual(run["selection_sha256"], digest(manifest))
        self.assertEqual(run["builds"], doc["builds"])
        for model, row in zip(doc["models"], decision["models"], strict=True):
            for key in ("id", "source", "family", "features"):
                self.assertEqual(row[key], model[key])
            applicable = {p for p in qualify.PROFILES if "excluded" not in model[p]}
            self.assertEqual(set(row["results"]), applicable)
            for outcome in row["results"].values():
                passed = all(
                    outcome.get(k) is True for k in ("behavior", "numerical", "layout", "effects")
                )
                self.assertIs(outcome["passed"], passed)
                if passed:
                    self.assertFalse(outcome["discrepancies"])
                else:
                    self.assertTrue(outcome["note"])
        self.assertEqual(qualify.summarize(decision["models"]), decision["summary"])
        self.assertEqual(decision["summary"]["passed"], passes)

    def test_first_selection_and_decision(self):
        self.assertEqual(digest(FIRST / "catalog-index.json"), catalog.INDEX_SHA256)
        self.check_selection(
            FIRST,
            catalog.COMBINED_SHA256,
            "d34a84f9ba748333f032fe1366671b47edfe5ef6819741c12f552384044d5e88",
        )
        self.assertEqual(
            digest(FIRST / "decision.json"),
            "3096a24dc1025c26ac14922be1474d794fbda6198e1754486cc5168ce8c8cf44",
        )
        self.check_decision(FIRST, "decision.json", 41)

    def test_second_selection_and_decision(self):
        self.check_selection(
            SECOND,
            fresh.PLAN_SHA256,
            "35ac8c78122a38a4d3f855c637bc73cda051265e7ff1b07d118741d2365da654",
        )
        self.assertEqual(
            digest(SECOND / "decision.json"),
            "808445fc61ac5c2a2ca2127583a7bf48c7b6b74a394c52659fa8729a468cc380",
        )
        self.check_decision(SECOND, "decision.json", 66)

    def test_ground_diagnostic_is_separate_from_the_capture_failures(self):
        study = read(EVIDENCE / "native" / "coastal.json")
        self.assertEqual(study["original_run_sha256"], digest(SECOND / "run.json"))
        self.assertEqual(study["builds"], read(SECOND / "run.json")["builds"])
        (model,) = (
            m for m in read(SECOND / "decision.json")["models"] if m["id"] == study["model"]
        )
        for p in qualify.PROFILES:
            self.assertFalse(model["results"][p]["passed"])
            self.assertIn("reference capture", model["results"][p]["note"])
            r = study["results"][p]
            self.assertTrue(r["clean_match"])
            self.assertEqual(r["comparison"]["printed_fields"], 2330)
            self.assertEqual(r["comparison"]["different_fields"], 0)

    def test_second_selection_provenance_and_readers(self):
        self.assertEqual(
            digest(qualify.HERE / "diagnostic-policy.md"),
            "c45963bb94c96c92b815b2e349057c10a3bd5f5509cd61dbe9e301673c6ff6ab",
        )
        index = fresh._index(SECOND / "source-index.json")
        origins = set()
        selected = {}
        entries = 0
        for source in index["sources"]:
            entries += len(source["members"])
            for item in fresh._objects(source):
                if item not in source["notices"]:
                    origins.add(source["project"])
                    selected[item["sha256"]] = fresh._url(source, item)
        self.assertEqual((len(index["sources"]), entries, len(origins)), (28, 319, 27))
        audit = read(SECOND / "audit.json")
        self.assertEqual(selected, {r["original_sha256"]: r["source"] for r in audit})
        self.assertEqual(len(selected), 82)
        first = read(FIRST / "audit.json")
        for key in ("original_sha256", "physical", "geometry", "records"):
            self.assertTrue({r[key] for r in audit}.isdisjoint(r[key] for r in first))
        self.assertEqual(
            read(FIRST / "run.json")["builds"]["fixed"],
            read(SECOND / "selection.json")["builds"]["fixed"],
        )
        self.assertEqual(
            read(FIRST / "run.json")["builds"]["free"],
            read(SECOND / "selection.json")["builds"]["free"],
        )

    def check_replay(self, first, replay):
        doc = read(first / "selection.json")
        current = read(replay / "selection.json")
        self.assertNotEqual(doc["builds"]["candidate"], current["builds"]["candidate"])
        doc["builds"]["candidate"] = current["builds"]["candidate"]
        self.assertEqual(doc, current)
        provenance = read(replay / "regression.json")
        self.assertEqual(provenance["kind"], "development regression")
        self.assertEqual(provenance["original_selection_sha256"], digest(first / "selection.json"))
        self.assertEqual(provenance["references_sha256"], digest(first / "references.json"))

    def test_development_replays_preserve_first_workload_and_count_each_program_once(self):
        replay = EVIDENCE / "regression"
        discovery = replay / "discovery"
        self.check_replay(FIRST, discovery)
        self.check_decision(discovery, "decision.json", 87)
        self.check_replay(FIRST, replay)
        self.assertEqual(
            digest(replay / "selection.json"),
            "8dc72352d4999026617985f2ff45db5ebd36a37746f7741c596f926dbe7657da",
        )
        for file, passes in (
            ("frozen-reader.json", 102),
            ("decision.json", 103),
            ("reviewed-reader.json", 104),
        ):
            self.check_decision(replay, file, passes)

    def test_reader_effects_on_the_same_reports(self):
        replay = EVIDENCE / "regression"
        hashes = {}
        results = []
        for name in ("frozen-reader", "decision", "reviewed-reader"):
            failures = set()
            for row in read(replay / (name + ".json"))["models"]:
                for profile, outcome in row["results"].items():
                    key = row["id"], profile
                    if not outcome["passed"]:
                        failures.add(key)
                    if "reference_sha256" in outcome:
                        pair = outcome["reference_sha256"], outcome["candidate_sha256"]
                        self.assertEqual(hashes.setdefault(key, pair), pair)
            results.append(failures)
        original, screen, reviewed = results
        self.assertEqual(len(hashes), 185)
        self.assertEqual(reviewed, {("xnec2c-71f582bacaccfa0f", "free")})
        self.assertEqual(screen, reviewed | {("xnec2c-0ccef1f7c33ba234", "free")})
        self.assertEqual(
            original, screen | {("xnec2c-f7b99a509c5e04a5", p) for p in qualify.PROFILES}
        )
