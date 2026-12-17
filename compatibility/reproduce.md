# Reproduce the compatibility results

Use the project root as the current directory. The [fixed](smoke/fixed.md) and [free](smoke/README.md) kits work independently with Python 3.10+. The [local Git layout](WORKTREES.md) explains the separate repository on the research machine. Source downloads, raw job directories and native executables live under ignored `.build/` paths.

## Check a change

Run [`make check-compatibility`](acceptance/check.md) in the workspace or a worktree. For another checkout, use `make check-compatibility COMPAT_CACHE=/path/to/original/.build`. This checks the current sources against the archived references. The following targets are useful for inspecting a particular suite or rebuilding the research evidence.

## Measure the installable backend

The [backend](../docs/backend.md) is independent of the archived prototype. The [development comparison](acceptance/README.md) reuses verified native outputs. In the original workspace run

```sh
make test-backend wheel
make measure-backend BACKEND_STUDY=.build/recovered-run
make measure-variants BACKEND_VARIANTS=.build/variants
make measure-native BACKEND_NATIVE=.build BACKEND_STUDY=.build/recovered-run
```

To reproduce from the canonical worktree, pass `PY=../../.venv/bin/python` and prefix the input paths with `../../`, including `BACKEND_NATIVE=../../.build`. Reports default to `.build/backend-reports` in the calling checkout. The full [trace checks](../docs/numerics.md#unrounded-comparison) need the archived unrounded arrays. The [variant generation commands](acceptance/README.md#replaying-the-additional-wire-variants) use separate, guarded Fortran jobs. See the [public model assessment](../docs/qualification.md) for both source selections, frozen registrations and [candidate-only replays](acceptance/evidence/phase3/dev6/README.md) using the original reference captures. The remaining instructions describe the reference study and its earlier prototype.

## Inspect or run a small job

The environment used here has `.venv/bin/python` for the tensor path and `.venv-scipy/bin/python` for SciPy and the external plotting package's reader. See the [feasibility environment](../research/reproduce.md) and [requirements](../requirements.txt). A single interpreter can cover both roles. The pinned run used Python 3.12.3, Torch 2.13.0+cpu, NumPy 2.5.5 and PyNEC 2.4.1 for the first interpreter, and NumPy 2.5.0, SciPy 1.18.0 and Matplotlib 3.11.0 for the second. Exact byte comparisons can depend on the host and libraries.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=.venv/bin/python
SCI=.venv-scipy/bin/python

python3 -B -S -m compatibility.smoke.kit
python3 -B -S -m compatibility.smoke.fixed
python3 -m compatibility.contracts.audit --paired
python3 -B -S -m compatibility.coverage --show geometry.ground
python3 -B -S -m compatibility.diagnostics --check --show 29
"$PY" -m compatibility.scorecard
"$PY" -m compatibility --dialect free benchmarks/models/half.nec
"$PY" -m compatibility --dialect fixed-bz --layout nec1981 benchmarks/fixed/half.nec
make PY="$PY" SCI="$SCI" test-compat
```

The [scorecard](scorecard.py) shows fixed-column and free-field counts separately. It counts an input as compared when numerical tables can be read on both sides. The layout column excludes storage omissions. The equal column requires agreement on all decoded fields. Pass a complete replay directory as the sole argument to audit that run. A directory with only the port studies leaves the fixed result unavailable.

The compatibility tests check frozen evidence, solver and parser behavior, rendering, numerical differences and negative cases. They build the C++17/OpenMP extension for one comparison and use the separate science interpreter for analytical checks. Source verification in the model tests is optional. Use `NEC_MODEL_CACHE=/path/to/cache` to select a populated model cache. Set it to the empty string to skip the optional archive test. The original study tests are separate.

```sh
make PY="$PY" SCI="$SCI" test test-probe test-formats
```

## Acquire the inputs once

**Skip this section if the caches and native build already exist.** Offline is the default. The exact build uses Ubuntu 24.04 x86-64, GCC 13, matching private GNU Fortran packages, GNU binutils including `nm`, gzip, dpkg-deb and the host runtime. Restoring the historical sources uses Poppler's `pdfimages`, NumPy and SciPy. Other manual checks use `pdftoppm` and `pdftotext`. The local compiler requires no system installation. See the [port prerequisites and flags](fortran/README.md#reproduce-the-experiment) and [historical extraction](printed/README.md#rebuild-and-check).

On a networked machine the following commands populate a new cache. If your shell has no network access, the same original files can be placed at the paths in the table below. SHA-256 is checked before unpacking source members or loading external reader code.

```sh
python3 -m compatibility.fortran.build --noble --fetch --output .build/reference
"$SCI" -m compatibility.printed.build --fetch --build .build/reference \
  --output .build/printed --check
python3 -m compatibility.printed.replay --printed .build/printed \
  --output .build/printed-guide --check
python3 -m compatibility.models.acquire --fetch
mkdir -p .build/readers
python3 -m pip download --no-deps --only-binary=:all: --dest .build/readers plot-antenna==2.4
curl --location --fail --output .build/readers/lsl-4.0.1.tar.gz \
  https://files.pythonhosted.org/packages/e0/a3/dacc5ff5c36e252f5bf0efb486bd137e64738bc37448bbea6810ece378c3/lsl-4.0.1.tar.gz
```

| Path | Contents | Verification |
| --- | --- | --- |
| `.build/acquisition/` | Four historical archives, two Ubuntu packages and the [Part II scan](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf) as `nec2prt2.pdf`. Save the packages as `gfortran-13-x86-64-linux-gnu.deb` and `libgfortran-13-dev.deb`. | [Port manifest](fortran/build.json), [transcription pins](printed/__init__.py) |
| `.build/model-sources/` | Eleven original downloads including the Part III scan and the separate xnec2c package. | [Source URLs, names and hashes](models/sources.tsv) |
| `.build/readers/` | `plot_antenna-2.4-py3-none-any.whl` and `lsl-4.0.1.tar.gz`. The probes read those files directly. | [plot-antenna](consumer.py) and [LSL](lwa.py) |
| Optional `.build/ground-sources/` | The archived Python NEC-81 package, wheel and published table. Keep the snapshot under `nov/nec81/`. | [Acquisition and pins](ground_reference/README.md#optional-network-acquisition) |
| Optional `.build/xnec-sources/` | Source archives for xnec2c 4.4.12 and 4.4.17. Only the four named source files are read per archive. | [Commands and checksums](impedance/README.md#replay) |
| Optional local PDF | Burke, LLNL-SM-791163, 24 September 2019. Never copied into Git. | [Report fingerprint](validation/README.md) |

For a fresh build using the existing cache, specify an unused path. The exact-manifest check is appropriate only on a matching host. The build does not modify the cached downloads.

```sh
python3 -m compatibility.fortran.build --noble --output .build/fresh-reference
cmp compatibility/fortran/build.json .build/fresh-reference/build.json
```

## Full offline replay

The [replay script](replay.py) needs the recorded Fortran build, Part II scan, model and reader caches, the two Python environments or equivalent and Poppler. It reconstructs NEC and SOMNEC under the run directory and checks the transcribed code, historical manual results, fixed and free comparisons, public examples, diagnostic controls, stateful cases, network, surface and file evidence. Allow roughly a gigabyte of scratch space per invocation. Use a new output directory. The script leaves archived evidence intact.

```sh
make PY="$PY" SCI="$SCI" REPLAY_DIR=.build/replay-a compat-replay
```

The extended run below adds both optional source caches, the supplied validation manual and the CPU operator comparison. Download those source caches using the linked instructions above. Omit the corresponding flags if unavailable. `--part-ii` accepts an alternative path to the identical scan. The default `--build` uses `.build/reference` and can also point to a matching fresh compiler tree.

```sh
make .build/fused.so
PDF="$HOME/Downloads/628476707-NEC5-Validation-Manual-092419.pdf"
"$PY" -m compatibility.replay --build .build/reference --dispatch \
  --ground-sources .build/ground-sources --xnec-sources .build/xnec-sources \
  --cache .build/model-sources --readers .build/readers \
  --science-python "$SCI" --nec5-pdf "$PDF" --output .build/replay-b
```

A successful run means the **saved observations reproduced**, including expected rejections, unsupported jobs, reference failures and numerical disagreement. Exact comparisons include the build record, the pilot, new examples, manual transcriptions, sampled ground data, lexical and execution probes, plot and binary file cases, standalone kits, reader projections and physical diagnostics. Raw wall and CPU timing numbers vary and are omitted from the comparison digests. The source files retain the measured times. The reference builds are for audited inputs only. Their preflight checks and subprocess timeouts do not provide an untrusted-input sandbox.

## Inspect a historical comparison

A successful replay leaves the generated sources and pinned executables in `printed/`, the guide reports in `printed-guide/`, and the direct [candidate results](printed_candidate/README.md) in `printed-candidate/results.tsv`. For the fixed dipole, inspect the two reports from the same input bytes. Choose the run directory you actually used.

```sh
run=.build/replay-a
"$PY" -m compatibility.scorecard "$run"
python3 -B -S -m compatibility.recount "$run" --check
native="$run/historical/core/half/printed"
candidate="$run/printed-candidate/core/half"
cmp benchmarks/fixed/half.nec "$native/nec.stdin"
"$PY" -m compatibility.audit "$native/nec.stdout" "$candidate/candidate.out"
```

The audit exits 1 because some printed quantities differ. For a separate run of the historical reference put each deck in a fresh process directory. The original NEC and SOMNEC both use fixed unit numbers. Run only trusted, reviewed inputs. A free-field deck or a file needing a ground grid or a saved matrix requires its own setup.

```sh
exe="$PWD/$run/printed/nec"
deck="$PWD/benchmarks/fixed/half.nec"
work="$(mktemp -d)"
(cd "$work" && "$exe" < "$deck" > half.out)
grep -A 4 'ANTENNA INPUT PARAMETERS' "$work/half.out"
```

## Reproduce individual results

To run the main comparison on a smaller selection, start with the 21-segment dipole or the two-execution example. Exact input bytes are stored as `case.nec`, the native report as `case.out` and the candidate as `candidate.out`. The folder also contains separate process logs and file hashes. Listed input and output paths can be inspected without recompiling the Fortran sources.

```sh
"$PY" -m compatibility.study --build .build/reference --out .build/sample \
  --cases half example1 fr_rp fr_xq_rp
job=.build/sample/nec2dx/core/half
"$PY" -m compatibility.audit "$job/case.out" "$job/candidate.out"
```

The audit returns **1** for this dipole because its printed values differ. The program reports **2** for uncomparable listings and **0** for equality of the checked fields. A zero result has narrower scope than byte identity or full backward compatibility.

To run just the paired study and its readers, use the following sequence. The analysis requires the entire study set for its examples and perturbations. The public study takes the raw output of [models.replay](models/README.md#reproduce) with its original-file cache enabled. The I3 comparison needs the [restored builds](lineage/README.md#replay). The [full replay](replay.py) shows how these commands fit together.

```sh
"$PY" -m compatibility.study --build .build/reference --out .build/paired
"$PY" -m compatibility.qualification .build/paired
"$SCI" -m compatibility.consumer .build/paired
"$PY" -m compatibility.lwa .build/paired
python3 -m compatibility.models.replay --build .build/reference \
  --cache .build/model-sources --output .build/model-run
"$PY" -m compatibility.public .build/model-run --out .build/paired-public
"$PY" -m compatibility.boundaries --build .build/reference --out .build/boundaries
```

The [frequency sensitivity test](frequency/README.md) requires the original study and public listings together. Its 27 observations include 18 jobs with deliberately changed frequencies. The full replay runs them separately from the same-input comparisons.

### Optional CPU extension comparison

The [dispatch experiment](dispatch.py) reads the baseline Torch listings from a completed replay. It runs separately so the standard native replay can use pure Torch without compiling the extension. Use the recorded CPU and toolchain to expect byte-level equality. Omit `--check` on another host and examine the resulting table.

```sh
make .build/fused.so
"$PY" -m compatibility.dispatch .build/replay-a --out .build/backend-check.csv --check
```

In [dispatch.csv](dispatch.csv), `differences_by_column` uses names for RP and one-based column numbers for other tables. `NE.4` is the first electric component magnitude. Counts include nulls. The row hashes omit timing lines. A zero in the operator column means plain tensor assembly or NumPy, according to the selected backend.

Additional instructions cover the [historical source](fortran/README.md), [grammar](grammar/README.md), [card state](sequences/README.md), [file behavior and errors](contracts/native.md), [deferred physics checks](validation/README.md) and [manual equation audit](validation/wait.md). On a different compiler or host, save fresh outputs under a new name and compare the differences explicitly. Do not replace the archived numerical evidence to make a replay pass.
