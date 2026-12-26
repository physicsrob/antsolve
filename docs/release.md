# Building and checking Antsolve

To run Antsolve, use the [installation and examples](../README.md#install-and-run-the-optimizer).
To develop it or run the tests, start with a Git checkout. The source
distribution contains the guides, examples and antenna data. The wheel
contains the pure-Python solvers, including the surface integration routines,
and the command-line interface. Its metadata includes
the [package guide](package.md).

## Test a change

Use Python 3.10 or newer. For a full run, install the development dependencies
in an activated environment. All Antsolve calculations run without an
external compiler.

```sh
python -m pip install -r requirements.txt
make test-backend
```

Run a single module with `python -m unittest tests.test_network_adapter`.
The Make targets set one BLAS and OpenMP thread per process. Set `PY` to
choose an interpreter. `make test-galerkin` can use a separate `SCI` interpreter
with SciPy and extended-precision NumPy for the independent wire integrals.

| Command | Scope |
| --- | --- |
| `make test-backend` | Quick checks of the deck reader, Python interface, CLI and gradients |
| `make test-compat` | NEC-2 card order, fixed fields, listings, networks and saved systems |
| `make test-design`, `make test-meshing` | Physical geometry, feeds, transforms and mesh selection |
| `make test-solvers` | Wire solvers, currents, fields, loading, diagnostics and derivatives |
| `make test-galerkin` | Integration, independent cylinder solutions and ground effects |
| `make test-measurements` | Six NBS arrays, a monopole on a cube, reciprocity and power |
| `make test-joint`, `make test-axial`, `make test-coated` | Coupled surfaces, rotational symmetry and two-wire lines |
| `make test` | Discover all unit tests |

All these checks work without a Fortran build, the study archives or a network
connection. Inspect any skips, especially if SciPy or extended precision is
unavailable. The [validation guide](validation.md) explains what the tests and
measurements establish.

## Verify a build

Run in a clean, unchanged checkout with Make, Git and uv installed. Use the
same Python and build tools to compare wheel bytes. Build from local packages
with `setuptools>=77.0.3` and `wheel` installed.

```sh
unset PYTHONPATH SOURCE_DATE_EPOCH
PY=$(command -v python)
make check-release PY="$PY"
version=$(sed -n 's/^__version__ = "\([^"]*\)"/\1/p' antsolve/_version.py)
wheel="dist/antsolve-${version}-py3-none-any.whl"
"$PY" -S -m tests.release_inventory dist .build/inventory --check --revision HEAD
```

* `make test-release-packaging` runs the small packaging checks alone.
  The wheel builder stages current files in a fresh
  directory. It normalizes file permissions and sets the builder's umask.
  Reproduce a wheel with the same tools and `SOURCE_DATE_EPOCH`. The
  default of `1797500769` matches the historical replay.
* The wheel check verifies all package bytes, the declared Python and
  dependency versions, entry point, wheel tag and `RECORD`. An isolated
  interpreter imports the wheel directly. It runs both standalone examples,
  derivative checks and ten additional decks with research packages,
  SciPy and PyNEC blocked.
* The source check verifies the archive inventory, file bytes and
  generated metadata. It resolves local links and image paths in every
  Markdown page against the archive's own contents. It normalizes archive
  ownership, permissions and timestamps, then rebuilds a byte-identical
  wheel with ordinary setuptools. It installs the wheel to an empty
  target, checks both entry points and runs the three-frequency
  [vertical](../examples/vertical.nec) through the installed console.
  It runs the README, design and example tests against the packaged
  files and writes SHA-256 digests for both artifacts once they pass.
* The inventory check expects one wheel, one source archive and their
  checksum file in the specified directory. It verifies both checksums,
  compares every tracked byte in the source archive with Git and checks
  both distributions against the checkout. Keep `inventory.json` and
  `files.tsv` with the build. They record the archive hashes, member
  hashes and declared license fields.
  Both packages must declare `Apache-2.0` and include `LICENSE` and `NOTICE`.
  The source archive must also include `CITATION.cff`.

After copying the distributions, verify the copies against the saved
checksums. From the directory containing all three files, run
`sha256sum -c "antsolve-${version}.sha256"`.

To exercise the lower dependency bounds, set `MIN` to the Python executable
of a separate Python 3.10 environment with NumPy 2.2.0, CPU PyTorch
2.6.0 and Numba 0.61.2. From the same checkout, run

```sh
"$MIN" -S -m tests.check_wheel "$wheel"
"$MIN" -I tests/joint/check_installed.py "$wheel"
```

The first command reuses the finished wheel for both guide examples,
derivative checks and ten additional decks. It checks the wire backend
and never imports the surface kernels. The second command compiles and
runs those kernels with the oldest supported Numba. A direct wheel
import usually has no Numba cache, so expect each run to compile them
again. Its checks are described below.

### Surface calculations

The isolated wheel check exercises drives, coupling, fields, heating and
derivatives in Antsolve's [three-dimensional surface solver](assemblies.md).
It includes a small assembly over soil, a pair of jacketed wires near a
sheet, a closed loop, bonded and stepped metal, dielectric interfaces, a
coax-fed monopole and an insulated dipole. It also runs the
[round mast example](design.md#resolve-the-current-around-a-thick-conductor)
from the design guide. `make test-backend` runs every other block of that
guide.

For just those checks, run `make check-joint-wheel PY="$PY"` after
`make check-release`. For a candidate, run the following command once.
It includes those checks and exercises selected code from the
[placement](dielectrics.md), [close pair and clearance](assemblies.md),
[feeder site](feeder-site.md), [insulated dipole](insulation.md)
and [insulated doublet](insulated-doublet.md) examples. The
`--assemblies` check also runs the [routed shield](roof-coax.md)
at +60 mm on its default mesh. It checks a signed transfer admittance,
source impedance, shield current and a complex far-field component
against saved Bempp-cl values with and without the choke. No Bempp
installation is needed to check the wheel.

```sh
make check-joint-wheel PY="$PY" JOINT_FLAGS="--placement --assemblies --fields"
```

### Match the historical replay to the wheel

Use this optional release check to reproduce the [NEC-2 baseline](qualification.md).
It needs the full Git history through revision `ea3f2d2` and the original
local Fortran reference cache. The [historical protocol](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/check.md)
describes its inputs. Set `COMPAT_CACHE` to their absolute path.

The runner checks out only the old test inputs and tools in a temporary
directory. It builds the wheel from the current checkout. The original
deck bytes matter here because NEC-2 echoes the comment cards in its report.
The comparison checks the frozen readers and tolerances before running.
Missing or changed references fail the check.

```sh
make check-compatibility PY="$PY" COMPAT_CACHE="$COMPAT_CACHE"
```

Set `reports` to `.build/check-compatibility/run-…` in this checkout,
using the run name printed by that invocation. Verify the identity of the
wheel before using the result.

```sh
"$PY" -S -m tests.check_replay "$wheel" "$reports/summary.json"
```

The cross-check verifies the replay's wheel digest, baseline, solver,
suite sizes and regression status. Each suite must meet or exceed its
[baseline pass count](qualification.md). The replay itself checks
individual programs so one improvement cannot hide a regression.
The cross-check also verifies both package digests and their contents against
the checkout. Different local builds have shared the same version and
filename. Edits to this guide change the source archive alone. Edits to
`docs/package.md` change both artifacts. Retain both checksums with
the exact commit, build environment, summary and test logs.

## Before publication

Antsolve’s own code uses the [Apache License 2.0](../LICENSE).
The [NOTICE](../NOTICE) supplies the project credit. We also invite
researchers to [cite Antsolve](../CITATION.cff) and application authors to
credit it in their documentation or About screen. These requests add no
license conditions.

1. Review third-party material separately. The developers read the
   NEC-2 Fortran listing and NEC2++ source when implementing compatibility.
   Neither solver requires NEC2++ or PyNEC. See the historical
   [source review](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/release/history.md) and
   [model source records](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/models/README.md).
   Keep private review records separate from distribution notices.
2. Review the actual inventories before signing off. Both packages include
   Antsolve’s Python solver code, including the Numba integration routines.
   The inventories exclude third-party source archives, the research corpus
   and personal designs. The source archive adds the [vertical](../examples/vertical.nec),
   both dialects of the [half-wave dipole](../examples/half.nec),
   the [three-element Yagi](../examples/README.md#trim-a-70-cm-yagi),
   the [14-element design and redesign](yagi.md#cut-list) and
   [construction-tolerance variants](tolerances.md). Review the plots
   and attributed data in the [measurement comparisons](accuracy.md)
   alongside the code and examples.
3. Use a distinct version for a changed distribution. Update the version
   in `CITATION.cff` with the package version. Check the notice paths in
   [pyproject.toml](../pyproject.toml) against the independent
   packaging checks. Review the
   [release notes](../CHANGELOG.md) and accuracy warnings, then build
   and check the exact files intended for distribution. Publishing and
   changing tags are separate owner actions.

## Publish a checked release

After approval, tag the verified commit as `vX.Y.Z` and attach the two
distributions and the checksum file to the corresponding GitHub release.
Keep the original hashes from the build.

In GitHub Actions, run [Publish to PyPI](https://github.com/physicsrob/antsolve/actions/workflows/publish.yml)
on that tag, supplying the wheel and source SHA-256 hashes. The workflow
checks both files against those hashes before it uses the `pypi` environment
and [Trusted Publishing](https://docs.pypi.org/trusted-publishers/) to upload
them. Pushing a branch or tag alone never publishes to PyPI.
