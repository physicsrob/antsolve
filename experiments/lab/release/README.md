# Which wheel passed?

A version string was insufficient to identify a local candidate. The
[original rc2 replay](../../../compatibility/acceptance/evidence/rc2/summary.json)
tested a wheel whose SHA-256 starts with `ec30fc182597`. The retained
field candidate at `0e0ff92` used exactly the same filename,
`antsolve-0.1.0rc2-py3-none-any.whl`, and starts with `2be472a8cf3a`.
Both summaries recorded zero regressions. The second wheel
matched all 152 package inputs at `b09e836`. Four shipped documents
changed between the field candidate and that checkout. The reader accepted
the retained pair against its original files and replay. Substituting the
first summary while keeping the same files failed the digest check.

## Check a candidate

Follow the [release guide](../../../docs/release.md#verify-a-build) in
the full checkout. After both the release check and historical replay
succeed, pass the wheel and that run's summary to the [reader](check.py).

```sh
python -S -m experiments.lab.release.check "$wheel" "$reports/summary.json"
```

The reader requires a completed NEC-2 replay against compatibility-dev6
with all six populations and no reported regressions. It compares the
wheel's name and digest with that report, checks the pair of files against
their SHA-256 sidecar, then compares the actual files and generated
metadata to the checkout. It uses only the standard library and Git in
a Git checkout. It writes nothing to the candidate.

The replay owns the pass decisions and known exceptions. This check
assumes a trusted report. A matching digest connects the report to
a wheel. Only the packaging checks also exercise the source archive.
Numerical accuracy and agreement with measurements have their own
[validation record](../../../docs/validation.md).

## Why normalize permissions?

A rebuild of `b09e836` used files from a Git archive with the
original timestamp and tools on Linux x86-64, Python 3.12.3,
setuptools 84.2.1 and wheel 0.48.0. All filenames, file contents,
compression sizes and timestamps matched the field wheel. The wheel
digest began with `eee2a740cef9`. Exactly eleven ZIP entries had
different permissions. These were the seven C++ files and four headers. The builder
copied their checkout modes, 0644 from the extracted files versus 0664
in the local checkout. The older rebuild wrote out files using its own
umask, so the same machine could reproduce a wheel while a second clean
checkout failed the byte comparison.

The [shared builder](../../../tests/build_wheel.py) stages the working
sources at 0644 and runs setuptools with umask 022. The checkout stays
untouched. The compatibility build and the setuptools rebuild from
the 272-file source archive produced the same wheel at `b4d962f`,
SHA-256 `bd0eb385700e213bec237a4b7b58f9343a73042e7748db7c7d468a7498c2f69a`.
This was a packaging experiment. It ran no simulations or historical replay.

Run `make test-release-packaging` for the [small regression cases](../../../tests/test_release_packaging.py).
A miniature project includes native source data and a stale build file.
It must produce identical wheels under umasks 002 and 077. Other cases
use a valid wheel `RECORD` with independently changed Python or dependency
bounds, entry points, tags or version. Source cases change the generated
package metadata and manifest. The replay checks reject a same-name wheel
with a different digest, a failed or incomplete replay and a changed archive.

## Changes following the review

* [Shared conventions](../../../antsolve/solvers/_conventions.py) now
  hold the constants, tensor conversions, drive and work checks. The
  [dependency tests](../../../tests/test_solver_architecture.py) guard
  the axial and coated-line packages against a dependency on the 3D
  implementation.
* The same tests compare setup keywords and defaults between
  `prepare_surfaces` and `solve_surfaces`. A test preparation records
  which arguments reach the setup and which reach the drive.
* The [README](../../../README.md) and [release notes](../../../CHANGELOG.md)
  now point to guides in the source distribution. Detailed experiments
  linked from the guides require a full checkout. The installed CLI
  and example checks run outside the source tree.
