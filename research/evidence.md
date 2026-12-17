# What each table measures

Use this index with the [CPU and library versions](../benchmarks/environment.json). The 62 CSV files under `benchmarks/` cover different questions. Three additional timing studies under `research/` measure startup, frequency sweeps and performance on the supported core suite. A row can be an antenna, a feed, a solver setting, a frequency or a repeat. The row counts exclude headers. Paths to generating modules are relative to `experiments/` in the research workspace. Only the numerical results and the portable checker are needed to read the study pack.

## Follow a dipole through the experiment

1. Start with the [model definitions](../experiments/reference/models.py) or the [free-field dipole](../benchmarks/models/half.nec). Look up `half` in the inventory, then find `half,free` in the feed checks. The geometry is a center-fed 0.5 m wire. Expect about 84.82 + j48.02 Ω. The pattern maximum is sampled on a finite grid.
2. The [reference adapter](../experiments/reference/engine.py) constructs a PyNEC context and extracts the numerical results. Use the same name in `plain.csv` and `reference.csv` to check what instrumentation changed. In `parity.csv` choose `order=legacy` for the historical numerical rule. Compare `coefficient_rel` with `current_rel`. They measure different quantities.
3. Then inspect `roundtrip.csv` for input quantization, `pipeline.csv` for the printed NumPy result and `torch_listings.csv` for the PyTorch result. The `cpp_reports.csv` columns count equality to a particular C++ writer. Numerical agreement and complete row identity are separate tests.
4. For ground, start with `horizontal_g1`, `horizontal_g0` and `horizontal_g2`. For comparison to published simulations, use `height_sweep.csv` with `n=21`. That sweep reports zenith gain. The other three models report a sampled peak and have 41 segments.

## Units and conventions

- `R` and `X` are the real and imaginary parts of impedance in Ω. Phasors are peak values. Power is in watts. Source and wire currents can differ at network terminals. The two-source cases have two rows per serialization in the feed checks.
- Frequencies in model and sweep summaries are MHz. Plain dimensions are metres unless marked otherwise. Angular samples are degrees. `gn` maps −1 to free space, 0 to the reflection approximation, 1 to perfect ground and 2 to Sommerfeld–Norton. `ek` selects the extended kernel.
- `*_rel` is dimensionless. Multiply by 100 for percent. In the primary parity tables vector and array errors use the Euclidean norm of the difference divided by the reference norm. `matrix_max_rel` is the largest relative entry error where the reference magnitude exceeds one millionth of the matrix maximum. `gain_max_db` there covers directions less than 60 dB below the reference peak.
- `sky_fraction` is the integral of linear gain over the sampled domain divided by 4π. Loss and the angular grid affect this quantity. A value near one alone cannot qualify a model.
- Timings are seconds unless specified. `solves_s` is a rate. `*_kib` denotes KiB. Empty cells indicate missing or inapplicable results. A −999.99 dB floor is a solver sentinel. Neither should be converted to zero.

## Decks and independent checkpoints

| Table | Rows | What to look for | Generator |
| --- | ---: | --- | --- |
| [inventory](../benchmarks/inventory.csv) | 64 | Core provenance, settings, eligibility and SHA-256 of each serialization. | `report.py` |
| [checks](../benchmarks/checks.csv) | 132 | One row per core feed. Join on name, style, tag and absolute segment. | `decks.py` |
| [nbs](../benchmarks/nbs/nbs.csv) | 102 | Range comparison by boom length in wavelengths. Start with scenario nominal. Difference is modeled minus measured relative gain. Inspect H and E widths too. | `reference/nbs.py` |
| [manual](../benchmarks/results/manual.csv) | 12 | Published impedances against the local library, with a separate diagnostic for the wavelength convention. | `reference/manual.py` |
| [scattering](../benchmarks/results/scattering.csv) | 2 | Two published plane-wave responses in dB. | `reference/manual.py` |
| [cebik](../benchmarks/results/cebik.csv) | 20 | W4RNL radius sweeps for the dipole and square, with and without EK. | `reference/cebik.py` |
| [guide](../benchmarks/results/guide.csv) | 26 | Two successive solves of example 1. Thirteen checkpoints per style for input, current, charge and electric field. | `reference/guide.py` |
| [near](../benchmarks/results/near.csv) | 18 | Complex E (V/m) and H (A/m) samples. Check error against the reference and against refined integration separately. | `reference/guide.py` |

## Interpretation and output

| Table | Rows | What to look for | Generator |
| --- | ---: | --- | --- |
| [execution](../benchmarks/results/execution.csv) | 22 | Cumulative counts of expensive operations after each card. Difference adjacent steps within a study. | `reference/execution.py` |
| [frequency_order](../benchmarks/results/frequency_order.csv) | 12 | Returned pattern order and broadside gain for different request sequences. | `reference/execution.py` |
| [junctions](../benchmarks/results/junctions.csv) | 204 | Split wires. Inspect outcome before interpreting impedance. The gaps here are in μm. | `reference/junctions.py` |
| [roundtrip](../benchmarks/results/roundtrip.csv) | 128 | Serialized input via the study parser and PyNEC compared with the original in-memory case. | `reference/roundtrip.py` |
| [pipeline](../benchmarks/results/pipeline.csv) | 132 | Study parser, NumPy solve, historical report sections and independent scan for both styles. | `reference/pipeline.py` |
| [fortran_cards](../benchmarks/results/fortran_cards.csv) | 184 | Independent GNU Fortran formatted reads. Fixed decks are the positive tests. Free decks probe wrong-format rejection. | `reference/fortran_records.py` |
| [fortran_rows](../benchmarks/results/fortran_rows.csv) | 132 | Same unrounded solution, different formatting routines. `wire_gnu` counts exact matches when the study writer keeps leading zeros. | `reference/fortran_records.py` |
| [cpp_geometry](../benchmarks/results/cpp_geometry.csv) | 184 | Counts per input file for GW and GE lines sent to the C++ free-field reader. Fixed input is a deliberate negative test. | `reference/text_io.py` |
| [cpp_reports](../benchmarks/results/cpp_reports.csv) | 71 | Free-field feed, current and pattern rows. Compare byte matches, printed values and the portable screen separately. | `reference/text_io.py` |
| [networks](../benchmarks/results/networks.csv) | 12 | Two-port and transmission-line examples. Compare source current, wire current, power balance and Kirchhoff residual. | `reference/networks.py` |

## Wire solution and physical checks

| Table | Rows | What to look for | Generator |
| --- | ---: | --- | --- |
| [plain](../benchmarks/results/plain.csv) | 64 | Uninstrumented PyNEC, first feed, total input power and pattern summary. | `reference/run.py` |
| [reference](../benchmarks/results/reference.csv) | 64 | Probed PyNEC, first feed and phase timings. Inner timers can overlap enclosing timers. | `reference/run.py` |
| [parity](../benchmarks/results/parity.csv) | 696 | Small cases crossed with two CPU libraries and six integration choices. | `tensor/compare.py` |
| [large](../benchmarks/results/large.csv) | 6 | Free-space reflector with 1,066 segments. Add its legacy rows to the small parity table for all 59 eligible cases per library. | `tensor/compare.py` |
| [challenge](../benchmarks/results/challenge.csv) | 192 | Post-development NumPy comparisons in 12 related families. Frequency is in MHz. | `reference/challenge.py` |
| [integrals](../benchmarks/results/integrals.csv) | 2,560 | Scalar kernel quadrature against an adaptive integral. Length in wavelengths, transverse and axial distances divided by length. A blank legacy error means the rule did not converge. | `tensor/integrals.py` |
| [invariants](../benchmarks/results/invariants.csv) | 12 | Symmetry, scaling, reciprocity, superposition, split wires and short-dipole limits. | `reference/physics.py` |
| [mesh](../benchmarks/results/mesh.csv) | 55 | Refinement of segment count. Inspect minimum length-to-radius ratio alongside impedance and gain. | `reference/physics.py` |
| [angular](../benchmarks/results/angular.csv) | 25 | Power integration versus angular resolution. The azimuth step is twice the polar step. | `reference/physics.py` |

## Ground models

| Table | Rows | What to look for | Generator |
| --- | ---: | --- | --- |
| [heights](../benchmarks/results/heights.csv) | 81 | PyNEC over 27 angle and clearance combinations and three ground methods. | `reference/physics.py` |
| [height_sweep](../benchmarks/results/height_sweep.csv) | 42 | Seven 40 m band heights, three meshes and two ground models. Compare local, independent ground calculation and published simulation columns. | `reference/height_sweep.py` |
| [spectral](../benchmarks/results/spectral.csv) | 27 | Direct half-space integrals, refinement, perfect-conductor control and reference comparisons. | `tensor/ground_study.py` |
| [ground_boundary](../benchmarks/results/ground_boundary.csv) | 36 | Impedance just below and above selected heights. Slopes are Ω/m. | `tensor/ground_study.py` |
| [ground_fields](../benchmarks/results/ground_fields.csv) | 8 | Field and peak comparisons on small cases. Frozen matrices isolate the projection. | `tensor/ground_study.py` |
| [ground_array](../benchmarks/results/ground_array.csv) | 3 | Large reflector. Compare peak change with errors in weaker directions and check refinement. | `tensor/ground_array.py` |

## Timing, reuse and numerical linear algebra

| Table | Rows | What to look for | Generator |
| --- | ---: | --- | --- |
| [scale](../benchmarks/results/scale.csv) | 238 | PyNEC per trial, size, ground and pattern flag. Compare medians within each combination. | `linear_algebra/scale.py` |
| [backends](../benchmarks/results/backends.csv) | 46 | Matrix assembly, solve and current projection by implementation and size. | `linear_algebra/backends.py` |
| [native_legacy](../benchmarks/results/native_legacy.csv) | 14 | Native free-space runs against PyNEC through currents. Worker count applies to assembly. | `linear_algebra/native_legacy.py` |
| [native_parity](../benchmarks/results/native_parity.csv) | 36 | Matrix and current checks for native assembly on the eligible free-space subset. | `linear_algebra/native_legacy.py` |
| [batch](../benchmarks/results/batch.csv) | 22 | Complete sweeps. Separate batching from reuse of identical segment offsets. | `tensor/batch.py` |
| [compile](../benchmarks/results/compile.csv) | 3 | Torch CPU matrix fill. Compare first call and steady state separately. | `tensor/compile_fill.py` |
| [reuse](../benchmarks/results/reuse.csv) | 160 | Fixed environment with moving driver. Group by environment size, ground and pattern flag. Keep initialization separate from warm time. | `incremental/reflector.py` |
| [updates](../benchmarks/results/updates.csv) | 2 | Series resistance and source changes. Algebra speedup excludes field evaluation. | `incremental/updates.py` |
| [circuit](../benchmarks/results/circuit.csv) | 16 | Log-periodic termination sweep with pattern samples. Compare include_setup with same_context at equal case count. | `incremental/circuit.py` |
| [precision](../benchmarks/results/precision.csv) | 256 | Mixed-precision solves and corrections. Check physical currents alongside backward error. | `linear_algebra/precision.py` |
| [gmres](../benchmarks/results/gmres.csv) | 6 | Preconditioner setup, iteration cost, convergence and current error against a dense solve. | `linear_algebra/iterative.py` |
| [rank](../benchmarks/results/rank.csv) | 36 | Off-diagonal singular values summarized by retained rank, storage ratio and discarded norm. | `linear_algebra/iterative.py` |
| [cutoff](../benchmarks/results/cutoff.csv) | 36 | Effect of far-interaction threshold KH on block rank and impedance. Rank suffixes 6 and 9 are decimal exponents of the inverse tolerance. | `linear_algebra/cutoff.py` |

## PyTorch and complete sweeps

| Table | Rows | What to look for | Generator |
| --- | ---: | --- | --- |
| [torch_parity](../benchmarks/results/torch_parity.csv) | 251 | 59 core and 192 additional solves. The path column records ordinary tensors or the CPU operator. | `tensor/torch_study.py` |
| [torch_listings](../benchmarks/results/torch_listings.csv) | 132 | Parsed decks through PyTorch and the selected report sections in two dialects. | `tensor/torch_study.py` |
| [torch_timings](../benchmarks/results/torch_timings.csv) | 62 | Complete CPU calls, independent fill and solve worker counts, plus the repeated-rod specialization. | `tensor/torch_study.py` |
| [torch_derivatives](../benchmarks/results/torch_derivatives.csv) | 58 | Operator derivatives, ordinary tensor results and finite perturbations with two integration rules. | `tensor/torch_study.py` |
| [torch_grad_cost](../benchmarks/results/torch_grad_cost.csv) | 8 | Forward and reverse time. Saved bytes count repeated saves during the forward pass. | `tensor/torch_study.py` |
| [torch_networks](../benchmarks/results/torch_networks.csv) | 24 | Two execution paths and two dialects on six network cases. | `incremental/torch_ports.py` |
| [torch_circuit](../benchmarks/results/torch_circuit.csv) | 16 | Complete termination studies with and without response preparation. | `incremental/torch_ports.py` |
| [torch_slopes](../benchmarks/results/torch_slopes.csv) | 9 | Termination derivatives of port resistance, reactance and gain versus live PyNEC perturbations. | `incremental/torch_ports.py` |
| [whole_sweep](../benchmarks/results/whole_sweep.csv) | 27 | Instrumented PyNEC and SciPy, five consecutive positions starting without cached factors. | `incremental/whole_sweep.py` |
| [startup](startup.csv) | 25 | Five fresh Linux processes per path, including imports. Optional, separate from the main replay. | `tensor/startup.py` |
| [frequency](frequency.csv) | 39 | 201 points on a single FR card, general and specialized PyTorch batches through impedance. Separate from the main replay. | `tensor/frequency.py` |
| [public_speed](public_speed.csv) | 510 | Supported core jobs with and without full pattern output. Warm libraries, new geometry and host arrays. Optional, separate from the main replay. | `tensor/public_speed.py` |

## Derivatives and design

| Table | Rows | What to look for | Generator |
| --- | ---: | --- | --- |
| [gradients](../benchmarks/results/gradients.csv) | 87 | Automatic, adjoint and centered derivatives. Suffixes 4, 5 and 6 denote relative steps 10⁻⁴, 10⁻⁵ and 10⁻⁶. | `gradients/study.py` |
| [reference_gradients](../benchmarks/results/reference_gradients.csv) | 29 | Legacy adjoint rechecked with PyNEC perturbations at the same three steps. | `gradients/recheck.py` |
| [boundaries](../benchmarks/results/boundaries.csv) | 24 | Change of branch near the point approximation. Compare local derivative, centered slope and jump. | `gradients/boundaries.py` |
| [memory](../benchmarks/results/memory.csv) | 12 | Per-process peak memory, saved tensor bytes and forward and backward time. | `gradients/memory.py` |
| [optimization](../benchmarks/results/optimization.csv) | 4 | Dipole and Yagi before and after center-frequency design, with a PyNEC recheck. | `gradients/study.py` |
| [robustness](../benchmarks/results/robustness.csv) | 1,428 | Pair initial and final rows by example, study and index. Dimension trials share the perturbation across designs. | `gradients/recheck.py` |
| [band](../benchmarks/results/band.csv) | 404 | Band-optimized designs across the frequency grid, including the training flag and two meshes. Mismatch is reflected power fraction. | `gradients/band.py` |
