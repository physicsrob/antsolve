# Reproduction guide

All commands run from the workspace root. The artifacts include measured data and two self-contained deck packs. They do not require any personal model, private file, credentials, remote worker or GPU. The [Makefile](../Makefile) contains the actual command sequence. Use the [environment fingerprint](../benchmarks/environment.json) for the exact measurements.

## Four levels of reproduction

| Goal | Command | Requirements |
| --- | --- | --- |
| Inspect the decks and results | Open [the case index](../benchmarks/README.md) and [measurements](measurements.md) | No dependencies |
| Solve from the input, compare the stored arrays, generate and read selected report rows | `make test-core` | Python and NumPy, frozen small reference data |
| Exercise both tensor libraries, the compiled fill, spectral controls, numerical updates and evidence checks | `make test` | NumPy, CPU Torch, SciPy, a C++17 compiler with OpenMP, GNU Make |
| Regenerate all benchmark tables and run the instrumentation checks | `bash experiments/reproduce.sh` | Above plus the pinned Linux PyNEC and GNU Fortran runtime builds, a working CPU Torch compiler toolchain and Bash |

Tests that read archived data check claims and invariants. They do not rerun expensive timings. The full reproduction starts with empty model and output folders. For a small smoke run with one Python, `python -m unittest tests.test_core tests.test_listing` skips the Makefile. The [model example](../README.md) uses PyTorch and includes NumPy-only substitutions. The [report example](compatibility.md) defaults to NumPy. Create the `.build` folder before saving temporary outputs there.

## What the 76 tests cover

Run `make test test-probe test-formats` for the full regression suite in this workspace. The 12 modules contain 76 test methods. A method can check many decks, fields or perturbations. The numerical cases and performance trials have their own counts in the [evidence index](evidence.md).

| Command | Tests | Scope |
| --- | ---: | --- |
| `make test-core` | 27 | [Wire and deck checks](../tests/test_core.py) (7), [listings and guide jobs](../tests/test_listing.py) (10), [portable report screening](../tests/test_screen.py) (6), [networks](../tests/test_networks.py) (4) |
| `make test-torch` | 12 | [Operator and response checks](../tests/test_torch_op.py) include graph capture, derivatives, batches, sweep restrictions and comparisons with stored results |
| Additional checks in `make test` | 28 | [Tensor kernels](../tests/test_tensor.py) (5), [archived numerical claims](../tests/test_results.py) (11), [reuse and integrals](../tests/test_updates.py) (6), [packages, measurements and ground](../tests/test_extensions.py) (6) |
| `make test-probe` | 4 | [Matrix capture and block reuse](../tests/test_probe.py) (2) and [live C++ text routines](../tests/test_text_io.py) (2) in isolated processes |
| `make test-formats` | 5 | [GNU Fortran record checks](../tests/test_fortran.py) exercise the runtime guard, implied decimals, deck records and printed rows |

`make test` includes the first three rows for **67 tests**. The two instrumented targets add nine. The [clean replay](replay.md) is a separate comparison of regenerated and archived data. The archived rebuild ran 73 tests. The final suite also checks the public timing examples against snapshots, frequency batches against individual solves, and rejection of invalid offset shortcuts. The three supplementary timing tables are outside the replay. Timings are descriptive and have no pass threshold.

## Environment

The original run used local cached packages in two isolated interpreters because of the available offline binaries. PY was CPython 3.12.3 with NumPy 2.5.5, PyNEC 2.4.1 and Torch 2.13.0+cpu. SCI was CPython 3.13.12 with NumPy 2.5.0, the same PyNEC module and SciPy 1.18.0. Either use one interpreter with compatible packages or set `PY` and `SCI` to different Python executable paths. The test suite and application code do not import one interpreter from the other. Virtual environments in this workspace refer to local cache paths. Recreate environments when moving the code.

On a new machine with package access, a starting point is

```sh
python3 -m venv .venv
.venv/bin/python -m pip install 'numpy>=2.2,<3'
make test-core
.venv/bin/python -m pip install -r requirements.txt
make test
```

The [requirements](../requirements.txt) are working ranges for the Python experiments, with the PyNEC version pinned. They are not a portable binary lockfile. The CPU-only variant of Torch may require selecting an appropriate wheel on another machine. For the live reference, verify the hash below. For a single explicit interpreter use `make PY=/path/to/python SCI=/path/to/python test`. The native path builds per host. Do not transfer a `-march=native` library between machines.

### Reference capture has a strict binary dependency

[probe.py](../experiments/reference/probe.py) verifies the SHA-256 of `_PyNEC.abi3.so` before loading [probe.cpp](../experiments/reference/probe.cpp). The recorded digest is `87ee3895a4cc0c86165d0d9ee6d8363bbb0e4e7b44f5ddb4ac3dd5fb42db5496`. To inspect an environment without importing the module, run

```sh
.venv/bin/python - <<'PY'
from hashlib import sha256
from importlib.util import find_spec
from pathlib import Path
print(sha256(Path(find_spec("_PyNEC").origin).read_bytes()).hexdigest())
PY
```

The probe uses Linux ELF symbol resolution to observe numerical routines and offsets from this wheel's debug type information. It must run before the first import of PyNEC in a dedicated single-thread process. Only the specified wire experiments are captured. The alternative solver callback and skipped fill region belong solely to the reuse experiment. A wrong object layout can abort the worker. Retain the digest guard. A new build needs an independently verified capture adapter or a diagnostic build exposing arrays through a documented interface. This mechanism is unsuitable for the production API.

For the [C++ text checks](../experiments/reference/text_io.py) the separate [text adapter](../experiments/reference/text_io.cpp) verifies the same binary through its Python caller. It calls the exported geometry-line parser and numeric result writers with live objects in a separate worker. It does not interpose on the numerical routines. Use `make text-io` after the decks have been generated, and keep the ABI guard in place.

On another wheel, use the uninstrumented API, `make plain` in a separate copy, or just work with the stored snapshots. The plain runs include the broader manual examples, networks and near fields. They can differ for a different binary. The 62 small archived snapshots are sufficient for core tests and the CPU tensor comparison without `--large`. The two large snapshots are regenerated under `.build/snapshots` by `make capture`. Do not import PyNEC and subsequently start a probe in the same process.

### Fortran record test

The [runtime adapter](../experiments/reference/fortran_runtime.py) uses formatted internal files in GNU Fortran's shared library. The installed `libgfortran5` is Ubuntu `14.2.0-4ubuntu2~24.04.2` for x86-64. SHA-256 of `libgfortran.so.5` is `b924330a718cdb988190c60fc8b2a2924c3057f530739ed9d788f5b126810815`. The adapter is isolated and verifies this digest before loading the compiler-specific ABI. Use `make formats` to compare the fixed records and selected numeric sections, and `make test-formats` to check the runtime, implied decimals, bad records and saved results. Each target uses its own process. No Fortran compiler or Fortran NEC executable is called. When changing platforms, use a native Fortran internal READ and WRITE harness with the descriptors in the adapter or requalify the ABI. Keep the guard intact.

## Full run and checks

```sh
make test test-probe test-formats
bash experiments/reproduce.sh
```

The [reproduction script](../experiments/reproduce.sh) copies the numerical sources, tests, Makefile and two standalone benchmark descriptions to a fresh directory under `.build/`. It uses the selected Python environments, starts a new Torch compilation cache and captures a log. It prints the working directory. The latest directory is also recorded in `.build/reprodir`. The full job takes roughly fifteen minutes on the measured CPU, with running time dominated by reference scaling, reuse and compilation. Allow at least a few GiB of available RAM for the larger transient tensors and substantial extra time on slower machines.

The script ends by running [replay.py](../experiments/replay.py). It compares input bytes, inventory, eligible archived arrays and non-timing CSV cells. It also reports the headline speedups in both runs. The comparison includes the two large snapshots when present in the original tree. The array tolerances are rtol 1e−10, atol 1e−12, and the default scalar tolerances are rtol 1e−9, atol 1e−12. They are deliberately strict for reruns on the same machine. One exception applies to the `gain_error_db` column in `reuse.csv` and `whole_sweep.csv`. This is already a difference of logarithmic pattern gains, maximized over the sampled directions. A preliminary clean rerun changed this residual by up to 1.14e−12 dB while the associated relative complex-field errors varied by less than 2e−14. We set the absolute tolerance on the change in this column to 1e−10 dB. Each individual run must still meet the 1e−6 dB [accuracy check](../tests/test_results.py). Use the scientific tolerances in [numerics.md](numerics.md) for portability studies. `--save` replaces [the replay digest](replay.md) after a successful comparison. `make all` instead overwrites measured outputs **in the current tree**.

| Stage | Output and dependence |
| --- | --- |
| `make reference` | Probed and plain numerical results, public checkpoints, control traces, endpoint tests, stress sample, input decks and per-feed checks |
| `make compare` | In-memory agreement and independent scalar quadrature. Needs the two large snapshots for the large run |
| `make study` | Gradient checks, cross-engine perturbations, single- and multi-frequency optimizations, memory and boundary tests |
| `make physics` | Mesh, angular, height, NBS, spectral, external 40 m band sweep and printed report experiments. Uses optimization results and snapshots |
| `make text-io` | Existing C++ geometry reader and result writer checks on the generated inputs, using the same pinned build |
| `make formats` | GNU Fortran formatted I/O on fixed inputs and unrounded results, plus wrong-dialect controls |
| `make reuse` | Stationary environment, repeated loads, repeated drives and a terminated array sweep |
| `make performance` | Phase timings, native comparison, precision, iteration, cutoff rank and batch sweeps |
| `make compile` | A cold and warm CPU Torch compilation study. Compiler support is version-dependent |
| `make sweep` | Five spacings from an empty factor cache, rotating order. Requires the pinned PyNEC probe and SciPy |
| `make torch-study` | PyTorch solve, derivatives, timings, reports and circuit experiments. Builds the local fill and reference probe. Requires the reference results, decks, snapshots and pinned PyNEC |
| `make test-torch` | Registration, graph capture, numerical derivatives and response tests. Builds the CPU operator with the system C++ compiler |
| `make report pack` | Rebuild the [digest and inventory](../experiments/report.py), [static figures](../experiments/figures.py), checksums and two deterministic archives from existing results |
| `make test test-probe test-formats` | Run the local tests and the isolated instrumentation and text checks |

The two archives contain only affirmative selections in [decks.py](../experiments/decks.py). The builder checks canonical input bytes and reads back the complete archive. The benchmark descriptions have no dependency on the research code. Generated artifacts contain no local source paths. There is no need to distribute `.build` or any local Python environment.

### Additional PyTorch timing experiments

For [the runnable examples](pytorch.md), activate the PY environment and run `make .build/fused.so`. The ordinary tensor path works independently of this local C++ build with `cpu_plan(model, accelerate=False)`. The registered operation accepts CPU float64 geometry and returns complex128 data. The operator and the stand-alone native comparison use the same shared library. Building them needs OpenMP and a C++17 compiler. No custom build of PyTorch is required.

Three optional Linux timing benchmarks use the live PyNEC module, CPU PyTorch, NumPy and the compiled fill. Run them one at a time on an otherwise idle host. They check results as they run. Their data is kept separate from the primary clean replay.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -m experiments.tensor.startup
.venv/bin/python -m experiments.tensor.public_speed
.venv/bin/python -m experiments.tensor.frequency
```

[Startup](../experiments/tensor/startup.py) writes [25 fresh-process measurements](startup.csv). [The public speed test](../experiments/tensor/public_speed.py) writes [the supported core measurements](public_speed.csv) and overrides CPU thread counts per path. Add `--summary` to the latter command to read existing results without rerunning. The [frequency study](../experiments/tensor/frequency.py) uses one FR card and independent spot calculations at every frequency in [seven 201-point sweeps](frequency.csv). The 1- and 4-thread studies are separate from the direct C++ baseline. Process launch and warm throughput answer different questions.

### Optional offline kit

Run `OPENBLAS_NUM_THREADS=1 .venv/bin/python -m experiments.share` after refreshing the decks, brief, replay digest and optional timing tables. The [kit builder](../experiments/share.py) selects specific documents and numerical files. It includes copies of the two deck packs, the same inputs in ordinary folders, a portable checker, and three selected prototype reports. It checks the package contents, internal links and checksums, extracts a fresh copy, then invokes the checker in isolated Python with site packages disabled. The solver, ABI diagnostics and large snapshots are excluded. The kit itself is generated separately from `make all`.

### Optional technical brief

The [eight-page brief](brief.pdf) is an editorial summary of the archived baseline. The [PDF generator](../experiments/brief.py) contains the narrative and headline values. If the baseline changes, review those values before rebuilding. The three vector charts use the saved SVGs generated by `make report`. To rebuild the PDF on the original Linux host, run `python3 -m experiments.brief` with ReportLab 4.1.0 and DejaVu fonts installed under `/usr/share/fonts/truetype/dejavu`. The PDF has a fixed study timestamp for reproducibility. This optional step is separate from the numerical pipeline and requires no solver, browser or rendering service.

## Stored numerical data

For each small case, open `benchmarks/results/NAME.npz` with `numpy.load` and default pickle loading disabled. The norms in the comparisons use full in-memory precision. The stored arrays have these conventions.

| Key | Interpretation |
| --- | --- |
| `matrix`, `rhs`, `coeff` | Complex tested-field matrix with observation rows and unknown columns, excitation and expansion coefficients |
| `basis` | One row per contribution, one-based physical segment and basis index followed by A, B and C |
| `geometry` | Rows of x, y, z, length, radius in wavelengths, unit direction x, y, z, and two legacy connection indexes |
| `wavelength` | Metres |
| `currents` | Complex physical segment center currents in amperes |
| `impedance`, `input_power` | Arrays in source order, port impedance in Ω and power in W |
| `gain`, `etheta`, `ephi` | Total gain in dBi and complex far-field coefficients. First dimension θ, second φ. See the [sampling convention](../benchmarks/README.md) |
| `sky_fraction` | Integral of linear gain over the sampled domain divided by 4π |

Machine-readable summaries live in [results](../benchmarks/results/). The [evidence index](evidence.md) maps the files to the experiments. The general reference summaries report the first source impedance and sum all input powers. For all feeds consult [checks.csv](../benchmarks/checks.csv). The [NBS CSV](../benchmarks/nbs/nbs.csv) is separate. The deterministic stress sample can also emit fixed-column approximations under `.build/challenge/fixed` with `python -m experiments.reference.challenge --decks`. Comparisons in `challenge.csv` use the unrounded generated parameters.

## Portable check of a folder of reports

The single file [check_reports.py](../experiments/check_reports.py) uses only the Python 3.10+ standard library. It can be moved beside the [main ZIP](../benchmarks/antsolve-decks.zip). The first argument can also be an extracted pack. For reports from a solver run on the corresponding files, the following examples use the repository layout.

```sh
python3 experiments/check_reports.py benchmarks/antsolve-decks.zip ./reports half horizontal_g0 phased
python3 experiments/check_reports.py benchmarks/antsolve-decks.zip ./fixed-reports --style fixed
```

Every expected result file is named `NAME.out`. Default input style is free. Without names the checker expects all 64 cases. It verifies input checksums for the selected style, reads the antenna input and radiation pattern tables, and writes CSV to stdout. The report must have the same feed order, tag and absolute segment identities, one standard pattern table and θ changing first. Screening limits are 0.1% on the complex voltage, current and impedance of each feed, 0.2% on port power, 0.05 dB on sampled peak gain and 0.02 absolute on integrated gain. An error or mismatch gives exit 1. An invalid invocation gives exit 2. The checker never invokes an external program. The guide, network, 40 m band height and NBS supplements have different observables and separate checks.

The [C++ results](../benchmarks/results/cpp_reports.csv) record `screen_*` columns on the 64 free-field cases. Both serializations of all eligible core [prototype listings](../benchmarks/results/pipeline.csv) must also pass this check during their generation. The code has positive and negative tests, including missing sections, wrong angle order, incorrect impedance, a changed peak and invocation with Python site packages disabled. A successful screen is one check of the numerical tables. Wider verification still requires existing consumer software.

## Future comparisons with other executables

[external.py](../experiments/reference/external.py) accepts saved reports or invokes local binaries. It uses a private temporary directory per input, a 120 s timeout, and one report per basename. The optional invocations below are prepared for machines with the corresponding installations.

```sh
python -m experiments.reference.external --reports /path/to/reports half phased
python -m experiments.reference.external --engine nec2c half horizontal_g1
python -m experiments.reference.external --engine nec2++ half
python -m experiments.reference.external --engine nec81 half
python -m experiments.reference.external --engine onec half
python -m experiments.reference.external --engine onec-nec2c half
python -m experiments.reference.external --engine nec2dxs --style fixed half
```

Omitting case names selects the 64 single-job models. `--style models` is free-field. The Fortran adapter targets the [stdin/stdout build](https://github.com/yeti01/nec2). The [Python NEC-81](https://udel.edu/~mm/nec81/) adapter uses positional file names. The two OpenNEC modes use the [documented format options](https://github.com/maurymarkowitz/OpenNEC/blob/main/docs/OpenNEC%20user%20manual.md). Results go to `.build/external/` with the binary hash when an engine is used. The default 1e−3 relative port screen is adjustable. Differences or missing rows give a nonzero exit code. Missing binaries stop with an explicit error. No external executable was available in this study. The command construction has unit tests. The port scanner has been exercised on historical numeric rows, actual C++ result sections and prototype-generated reports.
