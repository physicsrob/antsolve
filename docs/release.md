# Building and checking NEC-Neo

The [release notes](../CHANGELOG.md) describe the candidate. The [validation guide](validation.md) explains the evidence and known gaps. The commands below build local files only.

## Try the package

From a source checkout or an unpacked source distribution, use a clean environment with a supported Python and compatible CPU builds of PyTorch and NumPy.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install .
nec-neo --version
python examples/yagi_rejection.py
python examples/yagi_tolerances.py
nec-neo examples/yagi-modern.nec -o yagi.out
```

To install a wheel directly, substitute `python -m pip install dist/nec_neo-0.1.0rc2-py3-none-any.whl` for the installation command. The examples come with the source archive. The wheel includes the backend, console entry point and [standalone guide](package.md) in the metadata.

## Verify a build

Use the full repository for developer checks. The build below needs Make, uv, Python, setuptools 68 or newer, wheel and the runtime dependencies. Use the same interpreter for build and test. The Makefile looks for `.venv/bin/python` or accepts an explicit `PY`. The builds use the local environment with network resolution disabled.

```sh
make check-release PY="$(command -v python)"
(cd dist && sha256sum -c nec_neo-0.1.0rc2.sha256)
```

The [wheel check](../tests/check_wheel.py) verifies package files, the distribution record and entry point, then imports the wheel in an isolated interpreter. It blocks research packages, SciPy and PyNEC. The [isolated checks](../tests/wheel_smoke.py) run both standalone examples, verify derivatives of gain and impedance for each method and exercise ten additional deck inputs.

The [archive check](../tests/check_release.py) compares the source distribution with an explicit file inventory. It normalizes archive ownership, permissions and timestamps, rebuilds the wheel from the archive, and checks for byte equality. It then installs to an empty target, calls both entry points, and runs the README, worked example and design tests against the packaged sources. The checksum file names only the version under test. Reproducibility comparisons use the same build tools and `SOURCE_DATE_EPOCH`, by default `1797500769`.

To verify [the optional surface solver](assemblies.md) on Linux or macOS,
run `make check-joint-wheel` after `make check-release` with a C++17 compiler
available. The [isolated test](../tests/joint/check_installed.py) loads the
wheel directly, blocks research imports, verifies the error for a missing
compiler, then checks curved wires, shared factorization, heating in two
conductors and two solids, exterior fields and displacement gradients.
For a full replay of the guide and the placement steps, run
`python -I tests/joint/check_installed.py dist/nec_neo-0.1.0rc2-py3-none-any.whl --placement`.
Add `--assemblies` to run the [close-pair guide](assemblies.md)
and both refined examples with the installed solver. This checks the
support at 50 and 4.44 mm and compares reverse-mode derivatives of
detuning and copper heating with the archived forward derivatives.
Use `--fields` for [power over soil, a wall beside a feeder](feeder-site.md)
and [the insulated dipole](insulation.md). The isolated check always
includes a small assembly above soil and a compiler-free jacket solve.

## Check numerical behavior

| Command | What to inspect |
| --- | --- |
| `make test-backend` | Public Python and CLI behavior, assembly, output, reports and design examples |
| `make test-solvers` | Both solver interfaces, continuation, derivatives and the 113-case replay |
| `make test-galerkin` | Wire integration, derivatives and an independent [scientific reference run](../tests/check_galerkin_references.py) |
| `make test-joint` | Round and triangular elements, multiple drives and materials, gradients, fields, power, clearance and memory. Requires C++17 |
| `make test-axial` | Air gap, voltage span, finite jacket, fields, power and material derivatives. Uses only the runtime dependencies |
| `make check-field-evidence` | [Site and insulated dipole comparisons](../experiments/field/README.md) with the standard library |
| `make check-joint-evidence` | [Independent surface and volume comparisons](../experiments/joint/README.md), replayed from saved records with the standard library |
| `make check-assembly-evidence` | [Close wires, the doublet, two blocks and independent controls](../experiments/assembly/README.md), replayed with the standard library |
| `make test-solver-coverage` | All 87 programs on the requested intervals |
| `make test-solver-refinement` | Explicit wire subdivisions, including a rejected new contact |
| `make test-design test-meshing` | Physical layouts, parameter changes, warnings and mesh sensitivity |
| `make test-measurements` | Predictions for the existing six NBS Yagis and folded-dipole reference |
| `make check-compatibility` | A new wheel against the [local historical archives](../compatibility/acceptance/check.md) |

For `make test-galerkin`, set `SCI` to a Python interpreter with SciPy and NumPy providing at least 63 mantissa bits in `longdouble`. The scientific pass requires all 12 reference tests to run. The subsequent PyTorch pass can skip the seven SciPy-dependent checks if `PY` has no SciPy. For example, run `make test-galerkin PY=.venv/bin/python SCI=.venv-scipy/bin/python`.

The historical check requires the retained reference cache, which is outside the repository. `COMPAT_CACHE` selects it. A missing or corrupt reference makes that check incomplete. The [development baseline](qualification.md) records exceptions per program. Extra passes on other programs cannot compensate for a regression.

On the development machine, [research studies](research-index.md) use additional native tools and a separate SciPy interpreter. These are optional for running the backend.

## Before publication

**We haven’t selected a project license.** We consulted a published NEC-2 Fortran listing and the NEC2++ source when implementing the numerical kernels and report format. The [source inventory](../research/sources.md#implementation-provenance) records different notices in the NEC2++ source and PyNEC package metadata. Before distribution the owner needs to check which notices apply to this implementation, review the [backend sources](backend.md#implementation-provenance) and approve the license and credits.

1. Record the agreed license, credit and notices. Add the approved files and metadata to both builds, check their bytes in the package tests, then rebuild and verify the exact artifacts for distribution.
2. Keep the research checkout separate. The [model provenance notes](../compatibility/models/README.md) track third-party collections. Both builds contain the four source files for Modern's optional triangle kernels. They omit compiled programs, external archives, research corpora and personal designs. The source distribution includes two generated versions of the elementary dipole, the [quarter-wave vertical](../examples/vertical.nec) and six Yagi decks. Two show [trimming three elements](../examples/README.md#trim-a-70-cm-yagi). The others model [DK7ZB’s 14-element array, the rounded redesign](yagi.md#cut-list) and two [refits for construction errors](tolerances.md). The optional [search comparison](yagi.md#what-gradients-bought-us) uses SciPy.
3. Review the known compatibility limits, accuracy warnings and default change in the [release notes](../CHANGELOG.md). Run the historical comparison on the intended wheel sources. Save the version, hashes, build environment and test results. Publishing or changing tags is a separate owner action.
