"""Select one previously studied serialization per model ID and profile."""

import csv
from dataclasses import dataclass
from pathlib import Path

from ..fortran.build import sha
from ..fortran.pilot import listing_hash
from ..printed_candidate import rows, trials
from ..smoke import fixed, kit

PROFILES = {"fixed": ("fixed-bz", "nec1981"), "free": ("free", "nec2d")}

# Family labels describe the examples, independent of the candidate's capabilities.
_PUBLIC = {
    "dipole": "udel-wire01 udel-wire03 udel-wire07",
    "vertical": "udel-wire02 funet-monopole",
    "loop": "udel-wire04 funet-delta funet-quad",
    "yagi": "udel-wire05 udel-wire06 funet-yagi",
    "array": (
        "udel-wire08 udel-wire09 udel-wire10 funet-w1jr funet-auerbach funet-ra10 "
        "funet-ra20 funet-ra20x4 funet-tonna"
    ),
    "network": "guide05 funet-lpda",
    "loaded": "funet-rhombic",
    "ground-wave": "test299",
    "multi-job": "guide01-04 guide07-08 guide10",
    "surface": "guide06 guide09 " + " ".join(f"udel-patch{i:02}" for i in range(1, 11)),
}
_PUBLIC_FAMILY = {name: family for family, names in _PUBLIC.items() for name in names.split()}


@dataclass(frozen=True)
class Fixture:
    profile: str
    model: str
    input_sha256: str
    report: str
    listing_sha256: str
    guard: str = ""

    @property
    def cohort(self):
        group = self.model.split("/")[0]
        return group if group in ("public", "smoke", "variants") else "diagnostic"

    @property
    def family(self):
        group, name = self.model.split("/")
        if group == "public":
            return _PUBLIC_FAMILY[name]
        if group == "variants":
            return name.rsplit("_", 1)[0]
        if group == "smoke":
            if name.startswith("fr_"):
                return "sweep"
            if name.startswith("horizontal_") or name in ("inverted_v", "monopole"):
                return "ground"
            return "free-space"
        return group

    def load(self, study: Path):
        """Use only authenticated report/deck pairs. Never re-run a guarded job."""
        if self.guard:
            raise ValueError(self.guard)
        path = study / self.report
        fixed_format = self.profile == "fixed" and self.cohort != "variants"
        data = path.with_name("nec.stdin" if fixed_format else "case.nec").read_bytes()
        text = path.read_text(encoding="ascii")
        if sha(data) != self.input_sha256 or listing_hash(text) != self.listing_sha256:
            raise ValueError(f"reference deck or listing fingerprint differs in {path.parent}")
        # Public free reports were copied with only the input and output files.
        if self.cohort != "variants" and (fixed_format or self.cohort != "public"):
            engine = "nec" if fixed_format else "nec2dx"
            status = path.with_name(engine + ".status").read_text().strip()
            if status != "0" or path.with_name(engine + ".stderr").read_bytes():
                raise ValueError(f"unclean Fortran run in {path.parent}")
        return data, text


def _variants(profile):
    # These are the original seeded stress-study geometries. The ordinary
    # listings were checked against traced runs before saving the two files.
    engine = "nec" if profile == "fixed" else "nec2dx"
    pin = Path(__file__).with_name("evidence") / f"{engine}.tsv"
    with pin.open(encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["name"]
            if row["program"] != engine or row["family"] != name.rsplit("_", 1)[0]:
                raise ValueError("bad variant manifest")
            yield Fixture(
                profile,
                f"variants/{name}",
                row["input_sha256"],
                f"{engine}/{name}/case.out",
                row["listing_sha256"],
            )


def _smoke(profile):
    source = fixed if profile == "fixed" else kit
    for name, data, pin in source.cases():
        run = f"{pin['group']}/{pin['case']}"
        if profile == "fixed":
            path = f"historical/{run}/printed/nec.stdout"
            digest = pin["printed_sha256"]
        else:
            path = f"pilot/nec2dx/{run}/case.out"
            digest = pin["listing_sha256"]
        yield Fixture(profile, "smoke/" + name, sha(data), path, digest)


def _fixed():
    pins = {(r["family"], r["name"]): r for r in rows("printed_candidate/results.tsv")}
    for trial in trials():
        case = trial.case
        pin = pins.pop((case.family, case.name))
        model = f"{case.family}/{case.name}"
        report = trial.report or f"printed-candidate/{model}/nec.stdout"
        if sha(case.data) != pin["input_sha256"] or trial.source != pin["source"]:
            raise ValueError(f"fixed provenance mismatch for {model}")
        if trial.fingerprint and trial.fingerprint != pin["reference_hash"]:
            raise ValueError(f"fixed report mismatch for {model}")
        yield Fixture(
            "fixed", model, pin["input_sha256"], report, pin["reference_hash"], trial.guard
        )
    if pins:
        raise ValueError("missing fixed cases")


def _free():
    extra = {
        (r["family"], r["name"]): r["listing_sha256"] for r in rows("acceptance/free_untimed.tsv")
    }
    for suite in ("study", "public"):
        for pin in rows(f"evidence/{suite}/comparison.csv"):
            style, name = pin["family"], pin["name"]
            if pin["profile"] != "nec2dx" or (suite == "public" and style != "dx"):
                continue
            group = "public" if suite == "public" else style
            guard = "" if pin["reference"] == "completed" else pin["reference_note"]
            digest = pin["reference_untimed_sha256"]
            if not guard and not digest:
                digest = extra.pop((group, name))
            yield Fixture(
                "free",
                f"{group}/{name}",
                pin["input_sha256"] or pin["original_sha256"],
                f"{suite}/nec2dx/{style}/{name}/case.out",
                digest,
                guard,
            )
    if extra:
        raise ValueError("unused free report fingerprints")


def fixtures(suite="inventory", profile="both", names=()):
    """Keep the smoke kit separate. Its order probes differ from the study controls."""
    if profile not in (*PROFILES, "both") or suite not in (
        "inventory",
        "public",
        "smoke",
        "variants",
    ):
        raise ValueError(f"unknown profile or suite {profile} {suite}")
    total = {"inventory": 150, "public": 39, "smoke": 12, "variants": 192}[suite]
    selected = []
    ids = None
    missing = set(names)
    for key in PROFILES if profile == "both" else (profile,):
        if suite == "smoke":
            available = _smoke(key)
        elif suite == "variants":
            available = _variants(key)
        else:
            available = _fixed() if key == "fixed" else _free()
        cases = [f for f in available if suite != "public" or f.cohort == "public"]
        current = {f.model for f in cases}
        if len(cases) != total or len(current) != total or (ids is not None and ids != current):
            raise ValueError(f"duplicate, incomplete or inconsistent {suite} inventory")
        ids = current
        for item in cases:
            keys = (item.model, item.model.split("/")[1])
            if not names or set(names).intersection(keys):
                selected.append(item)
                missing.difference_update(keys)
    if missing:
        raise ValueError(f"unknown {suite} case(s) {sorted(missing)}")
    return sorted(selected, key=lambda f: (f.cohort, f.family, f.model, f.profile))
