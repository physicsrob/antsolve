"""One decision per selected model, including guards, rejections and missing evidence."""

from collections import defaultdict
import csv
from dataclasses import asdict, dataclass
from pathlib import Path

from ..fortran.pilot import listing_hash
from ..surface_reports import read_report
from .compare import Comparison, compare
from . import effects
from .inventory import Fixture, PROFILES

INCOMPLETE = (
    "guarded",
    "missing_reference",
    "reference_error",
    "unsupported",
    "rejected",
    "error",
    "unverified",
    "mismatch",
)


@dataclass(frozen=True)
class Result:
    case: Fixture
    status: str
    score: Comparison
    candidate_sha256: str = ""

    def row(self):
        f, s = self.case, self.score
        return dict(
            profile=f.profile,
            cohort=f.cohort,
            family=f.family,
            model=f.model,
            status=self.status,
            behavior=s.behavior,
            numerical=s.numerical,
            layout=s.layout,
            effects=s.effects,
            printed_fields=s.printed_fields,
            different_fields=s.different_fields,
            changed_gain_floors=s.changed_gain_floors,
            note=s.note,
            reference_untimed_sha256=f.listing_sha256,
            candidate_untimed_sha256=self.candidate_sha256,
            input_sha256=f.input_sha256,
        )


def evaluate(case, study, simulate, *, unsupported=(), reader=read_report):
    """Pass the same native input bytes to the candidate. No solver fallback."""

    def incomplete(status, reason):
        return Result(case, status, Comparison(None, None, None, str(reason)))

    if case.guard:
        return incomplete("guarded", case.guard)
    try:
        data, original = case.load(study)
        files = effects.load(study, case)
    except FileNotFoundError as exc:
        return incomplete("missing_reference", exc)
    except (OSError, ValueError) as exc:
        return incomplete("reference_error", exc)
    dialect, layout = PROFILES[case.profile]
    try:
        run = simulate(data, dialect=dialect, layout=layout)
        text, products = run.listing, getattr(run, "artifacts", {})
    except unsupported as exc:
        return incomplete("unsupported", exc)
    except ValueError as exc:
        return incomplete("rejected", exc)
    except Exception as exc:
        return incomplete("error", repr(exc))
    try:
        result = compare(
            original,
            text,
            reader=reader,
            reference_files=files,
            candidate_files=products,
            deck=data,
        )
        digest = listing_hash(text)
    except Exception as exc:
        return incomplete("error", f"comparison failed: {exc!r}")
    status = "unverified" if result.layout is None else "pass" if result.passed else "mismatch"
    return Result(case, status, result, digest)


def summary(results):
    """A joint row requires all selected profiles to pass on each model ID."""
    profiles = {r.case.profile for r in results}
    groups = defaultdict(lambda: defaultdict(dict))
    for r in results:
        f = r.case
        for profile in (f.profile, "joint") if len(profiles) > 1 else (f.profile,):
            for cohort, family in (("all", "all"), (f.cohort, "all"), (f.cohort, f.family)):
                model = groups[profile, cohort, family][f.model]
                if f.profile in model:
                    raise ValueError(f"duplicate score for {f.profile} {f.model}")
                model[f.profile] = r
    for (profile, cohort, family), models in sorted(groups.items()):
        if profile == "joint" and any(set(m) != profiles for m in models.values()):
            raise ValueError("missing profile in joint results")

        def successes(key):
            return sum(all(getattr(r.score, key) for r in m.values()) for m in models.values())

        yield dict(
            profile=profile,
            cohort=cohort,
            family=family,
            models=len(models),
            passed=successes("passed"),
            behavior=successes("behavior"),
            numerical=successes("numerical"),
            layout=successes("layout"),
            **{
                status: sum(any(r.status == status for r in m.values()) for m in models.values())
                for status in INCOMPLETE
            },
        )


def write(output: Path, results):
    if not results:
        raise ValueError("empty scorecard")
    output.mkdir(parents=True, exist_ok=True)
    counts = list(summary(results))
    scores = [r.row() for r in results]
    errors = [
        dict(profile=r.case.profile, model=r.case.model, observable=key, **asdict(worst))
        for r in results
        for key, worst in sorted(r.score.worst.items())
    ]
    for name, rows, fields in (
        ("scorecard", scores, scores[0].keys()),
        ("summary", counts, counts[0].keys()),
        (
            "observables",
            errors,
            ("profile", "model", "observable", "error", "limit", "location", "violations"),
        ),
    ):
        with (output / f"{name}.tsv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    return counts


def regressions(baseline: Path, results):
    """Keep every previously passing profile/model green, independent of exact bits."""
    with baseline.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    by_key = {(r["profile"], r["model"]): r for r in rows}
    if len(rows) != len(by_key):
        raise ValueError("duplicate model in baseline")
    problems = []
    for result in results:
        case = result.case
        key = case.profile, case.model
        row = by_key.get(key)
        if (
            not row
            or row["input_sha256"] != case.input_sha256
            or row["reference_untimed_sha256"] != case.listing_sha256
        ):
            raise ValueError(f"missing or different baseline reference for {key}")
        if row["status"] == "pass" and not result.score.passed:
            problems.append(f"{case.profile} {case.model} now {result.status}: {result.score.note}")
    return problems
