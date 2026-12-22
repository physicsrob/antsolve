# Building and checking Antsolve

The [release notes](../CHANGELOG.md) describe the candidate. The
[validation guide](validation.md) separates agreement with NEC-2,
independent numerical checks and comparisons with measurements.
These instructions build local files. [Publication decisions](#before-publication)
remain with the owner.

## Try the package

Use Python 3.10 or newer. The backend runs on the CPU with NumPy and
PyTorch. Start in a checkout or an unpacked source distribution.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install .
antsolve --version
python -I -m antsolve --version
antsolve examples/vertical.nec -o vertical.out
antsolve --compat examples/vertical.nec -o historical.out
```

Use fresh output names on each run. The first report uses the default solver.
The second uses the NEC-2 compatibility solver. The isolated Python command excludes the checkout
from the import path. To see exactly which package it found, run
`python -I -c 'import antsolve; print(antsolve.__file__)'`.

To try a particular wheel, set `wheel` to the path of that file. In a
fresh environment, use `python -m pip install "$wheel"` in place of
`python -m pip install .`. The wheel includes the library, the console
entry point and a [standalone guide](package.md) in its metadata.
The source archive adds the guides, selected data and [examples](../examples/README.md),
including `python examples/yagi_rejection.py` and
`python examples/yagi_tolerances.py`. Links into the test suites,
research and historical comparisons require the full checkout.

## Verify a build

Use a clean checkout of the candidate commit and keep it unchanged
through the checks. Use the same Python for building and testing, with
the runtime dependencies, setuptools and wheel installed. The [packaging
study](../experiments/lab/release/README.md) used setuptools 84.2.1 and wheel
0.48.0. The checkout also needs Make and uv, plus Git when checking
tracked files. Builds use the local environment offline.

```sh
unset PYTHONPATH SOURCE_DATE_EPOCH
PY=$(command -v python)
make check-release PY="$PY"
version=$(sed -n 's/^__version__ = "\([^"]*\)"/\1/p' antsolve/_version.py)
wheel="dist/antsolve-${version}-py3-none-any.whl"
(cd dist && sha256sum -c "antsolve-${version}.sha256")
"$PY" -S -m experiments.lab.notices.inventory dist .build/inventory --check --revision HEAD
```

* `make test-release-packaging` runs the small packaging checks alone.
  The [builder](../tests/build_wheel.py) stages current files in a fresh
  directory. It normalizes file permissions and sets the builder's umask.
  Reproduce a wheel with the same tools and `SOURCE_DATE_EPOCH`. The
  default of `1797500769` matches the historical replay.
* The [wheel check](../tests/check_wheel.py) verifies all package bytes,
  the Python and dependency versions, entry point, wheel tag and
  `RECORD`. An [isolated interpreter](../tests/wheel_smoke.py) runs
  both standalone examples, derivative checks and ten additional deck
  inputs with research packages, SciPy and PyNEC blocked.
* The [source check](../tests/check_release.py) verifies the archive
  inventory, file bytes and generated metadata. It normalizes archive
  ownership, permissions and timestamps, then rebuilds a byte-identical
  wheel with ordinary setuptools. It installs the wheel to an empty
  target, checks both entry points and runs README, design and example
  tests against the packaged files. It writes SHA-256 digests for both
  artifacts after these checks pass.
* The [inventory](../experiments/lab/notices/README.md) expects one wheel,
  one source archive and their checksum file in the specified directory.
  It checks the release inputs against Git, including every tracked byte
  of the source archive, and verifies both distributions against the
  checkout. Keep `inventory.json` and `files.tsv` with the build. They
  record the archive hashes, member hashes and declared license fields.
  An undeclared license is a valid result for a local candidate.

To exercise the lower dependency bounds, set `MIN` to the Python executable
of a separate Python 3.10 environment with NumPy 2.2.0 and CPU PyTorch
2.6.0. From the same checkout, run

```sh
"$MIN" -S -m tests.check_wheel "$wheel"
```

This reuses the finished wheel for both guide examples, derivative
checks and ten additional decks. It checks the wire backend. The
optional compiled surface solver has its own tests below.

### Optional surface calculations

Antsolve's [three-dimensional surface solver](assemblies.md) requires
Linux or macOS and a C++17 compiler. Set `CXX` to the compiler executable
if it is not `c++`. The [isolated check](../tests/joint/check_installed.py)
tests the missing-compiler diagnostic, compiles from the wheel and
exercises drives, coupling, fields, heating and derivatives. It includes
a small assembly over soil, a pair of jacketed wires near a sheet, a
closed loop, bonded and stepped metal, dielectric interfaces, a
coax-fed monopole and a compiler-free insulated dipole.

For just those checks, run `make check-joint-wheel PY="$PY"` after
`make check-release`. For a candidate, the following single command
also runs the [placement](dielectrics.md), [close pair and clearance](assemblies.md),
[feeder site](feeder-site.md), [insulated dipole](insulation.md)
and [insulated doublet](insulated-doublet.md) examples.

```sh
"$PY" -I tests/joint/check_installed.py "$wheel" --placement --assemblies --fields
```

### Match the historical replay to the wheel

The [historical comparison](../compatibility/acceptance/check.md) builds
another clean wheel and checks it in compatibility mode against local
reference archives. Set `COMPAT_CACHE` to their directory. A missing
or corrupt reference leaves this check incomplete. The
[development baseline](qualification.md) records exceptions per program.

```sh
make check-compatibility PY="$PY" COMPAT_CACHE="$COMPAT_CACHE"
```

Set `reports` to the exact directory printed by that run. In the same
candidate checkout, check that the wheel in `dist` is the one it tested.

```sh
"$PY" -S -m experiments.lab.release.check "$wheel" "$reports/summary.json"
```

The [cross-check](../experiments/lab/release/README.md) verifies the
replay's wheel digest, baseline, solver, suite sizes and regression
status. It also checks both package digests and their contents against
the checkout. Different local builds have shared the same version and
filename. Edits to this guide change the source archive alone. Edits to
`docs/package.md` change both artifacts. Retain both checksums with
the exact commit, build environment, summary and test logs.

## Check numerical behavior

The `test-*` targets exercise the code. The `check-*-evidence` targets
check the recorded data independently of a live solve.

| Command | What to inspect |
| --- | --- |
| `make test-backend` | Public Python and CLI behavior, assembly, output, reports and design examples |
| `make test-solvers` | Both solver interfaces, continuation, derivatives and the 113-case replay |
| `make test-galerkin` | Wire integration, derivatives and an independent [scientific reference run](../tests/check_galerkin_references.py) |
| `make test-joint` | Round and triangular elements, multiple drives and materials, gradients, fields, power, clearance and memory. Requires C++17 |
| `make test-axial` | Air gap, voltage span, finite jacket, fields, power and material derivatives. Uses only the runtime dependencies |
| `make test-lab` | Insulated lines, refinement, feeder model and independent dipole controls. Needs C++17 and a SciPy interpreter in `SCI` |
| `make test-sleeve` | Contacting insulation, end charges, standing waves and field comparisons. Needs C++17, PyTorch and SciPy together in `PY` |
| `make check-reconstruction-evidence` | [Measurement comparisons and numerical controls](../research/validation/reconstruction/README.md) for the antenna reports. Requires NumPy |
| `make test-measurement-models` | Geometry, current interpolation and terminal checks on the [parallel wires](../research/validation/ladder/README.md), [coaxial feed](../research/validation/feedstudy/README.md) and [rod cuts](../research/validation/resonance/README.md). Use PyTorch, NumPy and SciPy in `PY`, with SciPy and NumPy in `SCI` |
| `make check-sleeve-evidence` | Replay the [jacket, line, feed, site and tolerance comparisons](../experiments/sleeve/README.md) with the standard library |
| `make check-lab-evidence` | [Coatings, measured data and numerical resolution](../experiments/lab/README.md). Replays the saved comparisons and reports measurement misses |
| `make check-field-evidence` | [Site and insulated dipole comparisons](../experiments/field/README.md) with the standard library |
| `make check-joint-evidence` | [Independent surface and volume comparisons](../experiments/joint/README.md), replayed from saved records with the standard library |
| `make check-assembly-evidence` | [Close wires, the doublet, two blocks and independent controls](../experiments/assembly/README.md), replayed with the standard library |
| `make test-solver-coverage` | All 87 programs on the requested intervals |
| `make test-solver-refinement` | Explicit wire subdivisions, including a rejected new contact |
| `make test-design test-meshing` | Physical layouts, parameter changes, warnings and mesh sensitivity |
| `make test-measurements` | Predictions for the existing six NBS Yagis and folded-dipole reference |

For `make test-galerkin`, set `SCI` to a Python interpreter with SciPy and NumPy providing at least 63 mantissa bits in `longdouble`. The scientific pass requires at least 12 reference tests to run. The subsequent PyTorch pass can skip SciPy-dependent checks if `PY` has no SciPy. For example, run `make test-galerkin PY=.venv/bin/python SCI=.venv-scipy/bin/python`.

## Before publication

**The project license is undecided.** The developers consulted a
published NEC-2 Fortran listing and the NEC2++ source when implementing
the numerical kernels and report format. The full checkout contains
the [source inventory](../research/sources.md#implementation-provenance)
and [owner action list](../research/release/README.md). Review them
alongside the [backend notes](backend.md#implementation-provenance)
and the [model provenance records](../compatibility/models/README.md).

1. The owner reviews applicable notices, licenses, credits and permission
   to distribute the included models. Keep the review records separate
   from the notices selected for distribution.
   For approved SPDX terms, set `project.license` and `project.license-files`
   in `pyproject.toml` and raise the setuptools minimum to at least
   [77.0.0](https://setuptools.pypa.io/en/latest/userguide/pyproject_config.html).
   Record the expected expression and exact file list independently in
   [the packaging checks](../tests/release_terms.py). The builder stages
   these files and the checks compare their paths, bytes and declarations
   in both packages. They also flag unlisted conventional notice files
   at the project root and under `licenses/`.
2. Review the actual inventories before signing off. Both packages include
   the C++ sources and headers for Antsolve. Neither includes compiled
   solvers, third-party source archives, the research corpus or personal
   designs. The source archive adds the [vertical](../examples/vertical.nec),
   both dialects of the [half-wave dipole](../benchmarks/models/half.nec),
   the [three-element Yagi](../examples/README.md#trim-a-70-cm-yagi),
   the [14-element design and redesign](yagi.md#cut-list) and
   [construction-tolerance variants](tolerances.md). Review the plots
   and attributed data in the [measurement comparisons](accuracy.md)
   alongside the code and examples.
3. Use a distinct version for a changed distribution. Review the
   [release notes](../CHANGELOG.md) and accuracy warnings, then build
   and check the exact files intended for distribution. Publishing and
   changing tags are separate owner actions.
