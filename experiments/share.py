"""Package public measurements and a portable reader. Exclude the solver and build tree."""

import csv
import hashlib
import io
import posixpath
import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from .decks import ARCHIVE, BASE, ROOT, assets, pack, supplement
from .reference.listing import render

OUTPUT = ROOT / "research/antsolve-study.zip"
NOTES = """compatibility evidence findings gradients ground measurements numerics
performance pytorch replay reproduce sources speed""".split()
TABLES = """angular backends band batch boundaries cebik challenge circuit compile
cpp_geometry cpp_reports cutoff execution fortran_cards fortran_rows frequency_order gmres gradients ground_array
ground_boundary ground_fields guide height_sweep heights integrals invariants junctions
large manual memory mesh native_legacy native_parity near networks optimization parity
pipeline plain precision rank reference reference_gradients reuse robustness roundtrip
scale scattering spectral updates whole_sweep torch_parity torch_grad_cost torch_derivatives
torch_listings torch_timings torch_circuit torch_slopes torch_networks""".split()
EXAMPLES = ("half", "horizontal_g0", "phased")
LINK = re.compile(r"\[([^]]+)\]\(([^)]+)\)")
INTRO = """# Antsolve research kit • December 2026

Start with the [eight-page brief](research/brief.pdf), then the [PyNEC comparison](research/speed.md),
[PyTorch study](research/pytorch.md),
[findings](research/findings.md),
[architecture](ARCHITECTURE.md) and [roadmap](ROADMAP.md). The numerical study used one
live reference engine, PyNEC 2.4.1. The study covers selected wire problems and report
sections. It establishes neither full NEC-2 compatibility nor physical accuracy on new models.

## Check three example reports offline

Extract the study ZIP first. From the folder containing this file, run the following
with Python 3.10 or newer. No third-party packages are needed.

```sh
python3 experiments/check_reports.py benchmarks/antsolve-decks.zip examples half horizontal_g0 phased
```

Expect three `ok` rows. The example reports are selected sections written by the experimental
NumPy solver from the free-field decks. This verifies the checker and gives you a sample of the
format. To compare another engine, run it on those inputs, save each listing as `NAME.out`
and substitute its report directory for `examples`. Omit the case names to check all 64 core
reports. For fixed-column input add `--style fixed` and supply reports from those files.
Use [the instructions](research/reproduce.md) for thresholds and known limits.

## Inputs and data

- [Case catalogue](benchmarks/README.md) and [core inventory](benchmarks/inventory.csv).
  Start with [half](benchmarks/models/half.nec), [horizontal_g0](benchmarks/models/horizontal_g0.nec)
  and [phased](benchmarks/models/phased.nec).
- [Main deck pack](benchmarks/antsolve-decks.zip) includes network, two-execution and height supplements.
  [NBS supplement](benchmarks/nbs-688.zip) adds six Yagis and a folded dipole.
  You can pass these smaller archives on separately. Their contents are also available
  directly under `benchmarks/` and `benchmarks/nbs/`.
- [Evidence index](research/evidence.md) covers the CSV tables. [Reproduction notes](research/reproduce.md)
  explain the 62 small array snapshots and how to interpret them. The two large matrices,
  solver, instrumentation, development dependencies and test suite remain in the research workspace.
  Source paths in the notes refer to that workspace. The only executable source supplied here is
  the stand-alone report checker. [Technical sources](research/sources.md) give the provenance.
- [Checksums](SHA256SUMS) cover each other file in this kit. Run `sha256sum --check SHA256SUMS`
  where available to check the extracted bytes.
"""


def adapt_note(path, files):
    def replace(match):
        label, url = match.groups()
        if url.startswith(("https://", "http://", "#")):
            return match[0]
        target = posixpath.normpath(posixpath.join(posixpath.dirname(path), url.split("#")[0]))
        if target in files or any(p.startswith(target + "/") for p in files):
            return match[0]
        # Keep references to omitted sources readable offline. An unknown
        # path stays a link so validate_links still reports a broken reference.
        if (ROOT / target).exists():
            return f"{label} (`{target}`)"
        return match[0]

    return LINK.sub(replace, (ROOT / path).read_text()).encode()


def validate_links(files):
    for name, data in files.items():
        if name.endswith(".md"):
            for _, url in LINK.findall(data.decode()):
                if url.startswith(("https://", "http://", "#")):
                    continue
                key = posixpath.normpath(posixpath.join(posixpath.dirname(name), url.split("#")[0]))
                if key not in files and not any(p.startswith(key + "/") for p in files):
                    raise ValueError(f"Broken link in {name} to {url}")


def snapshot():
    files = {"README.md": INTRO.encode()}
    notes = ["ARCHITECTURE.md", "ROADMAP.md", *(f"research/{k}.md" for k in NOTES)]
    for name in [
        "experiments/check_reports.py",
        "research/brief.pdf",
        "research/startup.csv",
        "research/public_speed.csv",
        "research/frequency.csv",
        "benchmarks/environment.json",
        *(f"research/figures/{k}.svg" for k in ("ground", "band", "phases")),
        *(f"benchmarks/results/{k}.csv" for k in TABLES),
    ]:
        files[name] = (ROOT / name).read_bytes()
    for path, items, prefix in [
        (ARCHIVE, dict(assets()), "benchmarks/"),
        (BASE / "nbs-688.zip", dict(supplement()), "benchmarks/nbs/"),
    ]:
        blob = path.read_bytes()
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            if sorted(z.namelist()) != sorted(items) or any(
                z.read(k) != v for k, v in items.items()
            ):
                raise ValueError(f"Rebuild {path} first")
        validate_links(items)
        files["benchmarks/" + path.name] = blob
        files.update({prefix + k: v for k, v in items.items()})
    for row in csv.DictReader(io.StringIO(files["benchmarks/inventory.csv"].decode())):
        if row["snapshot"] == "True" and re.fullmatch(r"[a-zA-Z0-9_]+", row["name"]):
            name = f"benchmarks/results/{row['name']}.npz"
            files[name] = (ROOT / name).read_bytes()
    for name in EXAMPLES:
        deck = files[f"benchmarks/models/{name}.nec"].decode()
        files[f"examples/{name}.out"] = render(deck).encode()
    members = files.keys() | set(notes)
    for name in notes:
        files[name] = adapt_note(name, members)
    files["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in sorted(files.items())
    ).encode()
    validate_links(files)
    return files


def check_archive(path):
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(path) as z:
        z.extractall(tmp)
        for line in (Path(tmp) / "SHA256SUMS").read_text().splitlines():
            digest, name = line.split("  ", 1)
            if hashlib.sha256((Path(tmp) / name).read_bytes()).hexdigest() != digest:
                raise ValueError(f"Damaged file {name}")
        command = [
            sys.executable,
            "-I",
            "-S",
            "experiments/check_reports.py",
            "benchmarks/antsolve-decks.zip",
            "examples",
            *EXAMPLES,
        ]
        subprocess.run(command, cwd=tmp, check=True)


if __name__ == "__main__":
    pack(OUTPUT, snapshot())
    check_archive(OUTPUT)
