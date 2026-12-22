"""Match both distribution files to the checkout and the wheel to a completed replay."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from tests.check_release import verified_files
from tests.check_wheel import verify_contents

# Fixed program populations in compatibility-dev6. Scoring belongs to the
# replay, which tracks the identity of every regression and improvement.
MODELS = {"smoke": 12, "inventory": 150, "variants": 192, "first": 105, "second": 82, "spot": 5}


def verify(wheel, summary):
    digest = sha256(wheel.read_bytes()).hexdigest()
    if not isinstance(summary, dict):
        raise ValueError("expected a replay summary object")
    if summary.get("wheel") != wheel.name or summary.get("wheel_sha256") != digest:
        raise ValueError(f"replay did not test {wheel.name} with SHA-256 {digest}")
    if (
        summary.get("baseline") != "compatibility-dev6"
        or summary.get("solver") != "nec2"
        or summary.get("regressions") != 0
    ):
        raise ValueError("expected a successful NEC-2 replay against compatibility-dev6")
    suites = summary.get("suites", {})
    if not isinstance(suites, dict) or set(suites) != set(MODELS):
        raise ValueError("unexpected or missing replay suites")
    for name, models in MODELS.items():
        row = suites[name]
        if (
            not isinstance(row, dict)
            or row.get("models") != models
            or type(row.get("passed")) is not int
            or not 0 < row["passed"] <= models
            or row.get("regressions") != []
        ):
            raise ValueError(f"incomplete or failing replay suite {name}")

    result = verify_pair(wheel)
    if result["wheel_sha256"] != digest:
        raise ValueError("wheel changed during verification")
    return result


def verify_pair(wheel):
    """Check the exact pair without needing a historical replay or importing the wheel."""
    prefix = wheel.name.removesuffix("-py3-none-any.whl")
    archive = wheel.with_name(prefix + ".tar.gz")
    sidecar = wheel.with_name(prefix + ".sha256")
    digest = sha256(wheel.read_bytes()).hexdigest()
    archive_digest = sha256(archive.read_bytes()).hexdigest()
    if sidecar.read_text("ascii").splitlines() != [
        f"{digest}  {wheel.name}",
        f"{archive_digest}  {archive.name}",
    ]:
        raise ValueError(f"{sidecar.name} does not match both artifacts")
    package, _ = verify_contents(wheel)
    with archive.open("rb") as stream:
        files = verified_files(stream, prefix)
    return dict(
        wheel_sha256=digest, sdist_sha256=archive_digest, package=package, archive=len(files)
    )


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("wheel", type=Path, help="wheel beside the source archive and .sha256 file")
    cli.add_argument("summary", type=Path, help="summary.json from make check-compatibility")
    args = cli.parse_args()
    try:
        summary = json.loads(args.summary.read_bytes())
        result = verify(args.wheel, summary)
    except (OSError, ValueError) as exc:
        cli.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
