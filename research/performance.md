# Where the time goes

**Use one PyTorch solver, accelerate expensive assembly and reuse solved responses.** The [59-case workload comparison](speed.md) measures current requests, pattern requests and seven frequency sweeps. The [PyTorch operator study](pytorch.md) tests the programming model directly. This note covers the reference, standalone kernel and algorithms that motivated it. Workload and requested outputs determine the payoff. These experiments do not establish a universal crossover or a GPU speedup.

## Measurement protocol

All timings are seconds in the raw CSVs unless a column specifies a different unit. The [digest](measurements.md) converts most timings to milliseconds. The host used a Core Ultra 5 125H, Linux, CPU-only Torch and a powersave governor. The default was one BLAS thread. The PyTorch comparison also tests four-thread linear algebra. The OpenMP kernel separately requests one or four workers. These are development-machine measurements with no core affinity or thermal control. The [second build](replay.md) quantifies how much the headline numbers moved.

[scale.py](../experiments/linear_algebra/scale.py) uses 0.5 m long parallel rods, 1 mm radius, 6 cm apart and at z = 0.3 m at 299.792458 MHz. The free-space model keeps the same coordinates. There are 32 segments per rod above N = 16. The source is on the lower of the two middle segments of one central rod. This grows physical extent with problem size. It is a scaling experiment on one geometry family.

Each size, ground and observation choice runs in a fresh process, with repeated calls inside the process. The digest discards the first trial of the scaling run. The reference instrumentation records time inside selected functions, while the wall timer includes preparation, execution and extraction into Python. Internal timings may be nested, and extraction and other engine overhead are outside them. Summing the columns need not recover wall time. [Raw phase data](../benchmarks/results/scale.csv)

| PyNEC workload | Wall time | What dominated |
| --- | --- | --- |
| 64, free, currents | 1.03 ms | 0.78 ms fill |
| 64, free, full 3,660 directions | 15.91 ms | Pattern and extraction |
| 64, soil, currents | 16.70 ms | 13.81 ms ground setup |
| 1,024, free, currents | 417 ms | 246 ms factorization and 165 ms fill |
| 1,024, soil, currents | 935 ms | 662 ms fill and 250 ms factorization |
| 4,096, free, currents | 16.90 s | 14.47 s factorization |
| 4,096, soil, currents | 24.30 s | 14.45 s factorization and 9.77 s fill |

![Shares of CPU wall time spent on fill, factorization and other steps through currents, in free space and above soil](figures/phases.svg)

The last two phase rows each have only one post-warmup observation. Independent end-to-end timings below use all their own trials. Dense storage alone at N = 4,096 is 256 MiB. The phase process peaked near 307 MiB. Other algorithms that preserve the matrix, maintain factors and build intermediates can use considerably more.

## A matched compatibility benchmark

The candidate uses a Python plan, a [fused C++ matrix fill](../experiments/tensor/fused.cpp) through a [small C interface](../experiments/tensor/native.py), one NumPy solve and sparse current reconstruction. Both paths start with the same model and finish with all physical center currents. The PyNEC wrapper also retrieves its port summary. Neither path requests a radiation pattern. Neither includes text I/O. The native fill covers ordinary unloaded free-space wires only. It passed [36 parity cases](../benchmarks/results/native_parity.csv) with maximum relative current error below 4e−10.

[The timing script](../experiments/linear_algebra/native_legacy.py) alternates run order and uses the historical integral for both implementations. It includes topology and packing, unlike the isolated kernel measurements below. The ratios include the benefit of the vendor dense solve, changes in implementation and the selected fill thread count.

| Segments | PyNEC ms | Candidate, 1 worker ms | Candidate, 4 workers ms | Speedup with 4 workers |
| --- | --- | --- | --- | --- |
| 32 | 0.360 | 0.389 | 0.479 | 0.75× |
| 128 | 4.00 | 2.50 | 2.66 | 1.50× |
| 512 | 78.93 | 37.38 | 17.82 | 4.43× |
| 1,024 | 390.92 | 154.65 | 88.69 | 4.41× |
| 4,096 | 17,025.93 | 4,461.73 | 3,766.97 | 4.52× |

At 4,096 segments the four-worker fill was about 261 ms and the dense solve 3.50 s. Increasing the number of fill threads alone has limited headroom there. At 32 segments call overhead and thread startup matter more. Use single-threaded small jobs and choose whether to parallelize frequencies, fills or the solve. The [raw medians](../benchmarks/results/native_legacy.csv) use 7 to 2 trials as sizes increase.

The native timing above uses NumPy and a standalone compiled fill. A later [matched experiment](pytorch.md) used the same C++ function inside a registered PyTorch operation. With four assembly workers and one solver thread, the same irregular problem took 93.74 ms in the direct implementation and 95.25 ms in PyTorch. This is why the initial timing advantage of native assembly does not imply a need for a separate native application.

### Backend and compiler comparisons

With the same **fixed six-point** rule, the [isolated 1,024-segment fills](../benchmarks/results/backends.csv) took 133 ms in the single-thread compiled kernel, 38.5 ms with four fill workers, 626 ms in NumPy and 640 ms in eager CPU Torch. The two tensor libraries were tiled at this size. These numbers measure fill and use a different rule from the preceding table. A straightforward tensor translation has excessive intermediate memory traffic. A fused loop can write a row while the geometry and local weights are hot.

[torch.compile](../benchmarks/results/compile.csv) incurred 14.44 s for its first 64-segment call in this run, after 3.08 s preparation. The compiler warned about unsupported complex code generation. At 512 the warm compiled fill was 199 ms, eager 217 ms. This is one compiler, graph and CPU combination. Retest with other layouts and actual target hardware before making larger claims.

## Reuse across related requests

### Fixed frequency and geometry

For 100 single-segment voltage right-hand sides on the 63-segment Yagi, factoring once and solving a dense right-hand-side block took 0.189 ms versus 4.89 ms refactoring each time. The 100 locations cycle through 63 segments. There are at most 63 independent columns.

For 1,000 resistances from 0 to 200 Ω on a passive element, the series load changes a row of M by `r e_i vᵀ`. Let `u = solve(M,e_i)` and `x₀ = solve(M,q)`. Then `x(r) = x₀ − u r(vᵀx₀)/(1+r vᵀu)`. This ordinary transpose is part of the update, distinct from the conjugate transpose used by an adjoint. The [code](../experiments/incremental/updates.py) rejects near-zero denominators. For production, check the full residual and refactor a suspect update.

The measured time was 0.263 ms versus 55.75 ms for full refactorization of the 1,000 cases. **The 26× and 212× ratios apply to algebra only.** The original matrix was already available. The [controls](../benchmarks/results/updates.csv) ran PyNEC afresh on every configuration and compared every current vector, with maximum relative error below 7e−12. Observation, export and solver initialization costs do not inherit the algebra speedups.

### Repeated terminations on a published antenna

[Example 5](../benchmarks/networks/free/manual5.nec) is a small log-periodic array with 78 segments and 12 terminals. For a new end resistance the electrical geometry is unchanged. [The NumPy batch experiment](../experiments/incremental/circuit.py) computes all 12 unit-voltage responses at once and projects them into wire currents and complex electric fields at 37 fixed angles. It then solves one 11 × 11 network system per termination and combines the response columns. Each query returns source impedance, all wire currents, both complex field components and gain. See [the circuit derivation](numerics.md).

| Number of terminations | PyNEC fresh, ms | PyNEC same context, ms | Batch with setup, ms | Batch already prepared, ms |
| --- | --- | --- | --- | --- |
| 1 | 1.81 | 1.79 | 9.46 | 0.062 |
| 5 | 9.14 | 3.63 | 9.92 | 0.075 |
| 25 | 45.21 | 13.01 | 10.07 | 0.119 |
| 101 | 183.47 | 47.47 | 10.47 | 0.290 |

Times are for the **whole sweep**. The [measurements](../benchmarks/results/circuit.csv) used one warm-up of each path and the median of eight trials, rotating path order. The one-item case uses the 50 Ω termination. Other batches cover 5 to 500 Ω with logarithmic spacing. The pattern runs from θ = 0° through 180° in 5° steps at φ = 0°. The PyNEC reuse path sends the 11 TL cards again on one existing context. It gives the same results as starting afresh. The batched path precomputes the field for the *given* grid. Changing angles requires new projections. Both setup-inclusive paths start from in-memory geometry, with no parsing or report generation.

For 101 terminations the prepared-column design with setup was 4.53× faster than reusing PyNEC. For a single solve, that preparation made the batch path over five times slower. Largest relative current and field differences against the fresh reference were below 8e−11 and worst gain error outside deep nulls was below 3.3e−9 dB. The throughput advantage combines reuse, batching and fewer Python calls. This experiment supports exposing query batches and terminal responses explicitly. It does not identify a universal threshold.

We repeated the exercise using [PyTorch responses](pytorch.md). At one thread, with preparation included, 101 terminations took 14.66 ms with tensor expressions and 4.24 ms with the CPU operator. The corresponding reused PyNEC context took 47.81 ms. Across the two experiments the difference in preparation costs matters more than the speed of the final small circuit solves.

### Moving a disconnected antenna

A generic fixture uses 25 passive horizontal 0.6 m rods occupying heights 0.25 to 1.25 m, and a separate 0.48 m driven wire at 0.75 m. Each has 41 segments. Move the driver between 0.10 and 0.30 m in front of the passive plane. Use Sommerfeld–Norton ground, εr = 13, σ = 0.005 S/m. There are three additional size/ground comparisons. [Geometry](../benchmarks/models/reflector_soil.nec)

The [worker](../experiments/incremental/reflector.py) suppresses the stationary–stationary interactions in the instrumented legacy fill and uses [block elimination](../experiments/incremental/schur.py) to retain only the stationary LU. It computes both coupling blocks anew. It checks the stationary block at three spacings, compares newly computed blocks bit for bit to a full assembly and checks outputs at five spacings. Frequency, fixed geometry, stationary loads, soil, ground and kernel changes invalidate the cache. The driver must remain on one side of the stationary plane at a clearance greater than the summed radii and greater than 0.001 times either segment length. This rules out touching wires and accidental near-joins for this geometry. There is no general-purpose graph-partition proof here.

| Observation for 1,025 + 41 | PyNEC | Full LAPACK | Initialize + first solve | Reuse |
| --- | --- | --- | --- | --- |
| Currents | 910.5 ms | 718.4 ms | 721.0 ms | 76.1 ms |
| Currents plus 1,860 directions | 1,043.4 ms | 870.2 ms | 855.1 ms | 203.4 ms |

Each value is the median of five different spacings, interleaving methods. A new full LAPACK solve uses the same assembly path, so 9.45× through currents isolates much of the gain from avoiding work. The 11.97× ratio uses stock numerical routines with the timing probe. The native implementation could also cache ground tables and field projections. The experiment still allocates the full dense array and pays for setup. For ten current requests, using the medians as a simple cost model, initialization plus nine reuses would cost about 1.41 s, versus 7.18 s for ten full LAPACK solves. This is an estimate, separate from measured per-call times.

All [160 method rows](../benchmarks/results/reuse.csv) include the checks for the four configurations, fields on and off. The maximum relative current difference is below 2e−13. The smallest free-space example improves by only 1.08× with fields. Preserve distinct preparation, solve and observation operations in the API.

### Five spacings from an empty cache

The [full sweep](../experiments/incremental/whole_sweep.py) starts the clock before constructing the worker or geometry. It includes the initial solution, all subsequent solves and result extraction. Each method sees the same five positions. We rotated both the first position and the order of the three methods, and took the median of three complete runs. Libraries and the reference probe were already loaded. These are measured totals, distinct from the ten-position estimate above.

| Five positions, ms | PyNEC | Full LAPACK | Retained stationary block |
| --- | ---: | ---: | ---: |
| 77 + 11, free space with fields | 126.16 | 125.00 | 119.33 |
| 1,025 + 41, soil through currents | 4,864.57 | 3,867.27 | 1,086.51 |
| 1,025 + 41, soil with fields | 5,189.07 | 4,338.18 | 1,699.46 |

On the larger case this is a 4.48× speedup over PyNEC through currents and 3.05× with fields. Relative to full LAPACK the factors are 3.56× and 2.55×. Across [all runs](../benchmarks/results/whole_sweep.csv) relative input power and current errors remained below 1.06e−13 and 6.70e−14, respectively. The largest tested gain error was below 1.16e−11 dB. The experiment uses the PyNEC matrix probe and SciPy. It establishes the value of block reuse. GN 2 remains outside the PyTorch solver.

### Many similar shapes

A uniform straight wire has repeated **signed** separations. Compute the three bare fields at 2N−1 offsets before applying end corrections, basis maps and loads. No assumption of a Toeplitz final matrix is needed. Batch independent electrical problems only after removing those repeated interactions.

| 51-segment dipole, CPU | 201 frequencies | 1,000 lengths |
| --- | --- | --- |
| PyNEC, fresh context each time | 125 ms | 621 ms |
| NumPy all pairs, fixed 6, batch 16 | 327 ms | 1,579 ms |
| NumPy offsets, fixed 6, batch 16 | 45 ms | 164 ms |
| NumPy offsets, legacy, batch 64 | 59 ms | 260 ms |
| Torch offsets, legacy, batch 64 | 70 ms | 378 ms |

[Batch data](../benchmarks/results/batch.csv) covers 250–350 MHz and 0.4–0.6 m. Timings use a prepared tensor plan, fresh PyNEC contexts and feed impedance as the requested result. The comparison describes these workflows. The [later FR comparison](speed.md) includes one multi-frequency card and plan setup, with a second test of the same 51-segment wire. It also covers horizontal dipoles above ground and an inverted V. The legacy NumPy offset cases had maximum relative port error below 3e−10. The fixed rule approached 7.3e−6.

## Precision and scale

The [mixed-precision experiment](../benchmarks/results/precision.csv) starts with an already assembled complex128 matrix. It factors a complex64 copy and uses the original for double-precision residuals. On 64 cases the worst relative port error went from 2.19e−4 to 4.79e−8 after one correction, and 1.04e−11 after two. The largest estimated 1-norm condition number was about 21,693. The study says little about substantially worse conditioning or single-precision assembly. Refinement needs an error check and a double-precision fallback.

[Dense GMRES](../benchmarks/results/gmres.csv) on the 1,066-unknown systems used 50-vector restarts, at most ten cycles and relative residual 1e−8. Without a preconditioner both reached 500 steps without meeting the target. Factoring 41-segment diagonal blocks reduced counts to 20 free and 23 over soil. With 205-segment blocks the counts were 13 and 17. Iteration plus setup then cost about 20 and 22 ms against a 69–70 ms direct solve. These timings exclude assembly, still use dense matrix-vector products and favor a single right-hand side. Many right-hand sides favor reusable factors.

[Block singular values](../benchmarks/results/rank.csv) and a [controlled cutoff change](../benchmarks/results/cutoff.csv) suggest caution before selecting a fast solver. A 164 × 164 block between groups of four rods with a minimum separation of 0.75 m had the following ranks at σ/σ₁ > 1e−6.

| Ground | Default KH = 1 | KH = 999 | Absolute port change |
| --- | --- | --- | --- |
| Free | 92 | 12 | 3.09 μΩ |
| Sommerfeld–Norton | 99 | 37 | 88.2 μΩ |

The abrupt point-element switch increases rank even when the port barely changes. Storing two dense rank-92 factors can cost more than storing this entire block. Test a smooth far operator plus a localized compatibility correction before committing to hierarchical compression. This work implements no FMM, H-matrix or matrix-free acceleration. [Related work](sources.md)

## Next benchmark

Compare optimized dense LU, retained factors, block-preconditioned iteration and a GPU implementation on the same published models. Include cold initialization, data transfer, accuracy checks, peak host/device memory and results through the observation requested by the application. Use separate curves for one solve, independent frequencies, repeated sources and moving subassemblies. Keep the same numerical profile across devices. A new hardware path earns its place if it wins a defined workload after these costs.
