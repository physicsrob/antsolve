# Should we build Antsolve?

**Yes, starting with a small PyTorch backend and one optional accelerated assembly operator.** The original wire formulation is tractable, small enough to inspect numerically, and useful beyond a compatibility project. The strongest product idea is a persistent electromagnetic model that answers many related questions. A single NEC deck is one way of describing those questions.

The main risk has moved. We can reproduce the ordinary wire mathematics on this corpus. We have much less evidence about the long tail of real decks, historical formatting conventions, Sommerfeld ground, wire–patch connections and arbitrary circuit groups. Put the next engineering month there before investing heavily in a hardware backend. Compare an extension of [OpenNEC](https://github.com/maurymarkowitz/OpenNEC), [NEC2++](https://github.com/tmolteno/necpp) or [NEC-81 in Python](https://udel.edu/~mm/nec81/) with a new core before committing to a standalone implementation.

## What changes with the workload?

[On all 59 supported core cases](speed.md), the four-thread PyTorch solver with optional acceleration won just four times through currents. Request the complete sampled pattern and it won 55 times. With one thread the counts were two and 36. The typical case is small, with 31 segments at the median. Four pattern jobs still favored PyNEC, all above ground.

A 201-frequency sweep of a horizontal wire over simple soil took 163 ms on one PyNEC FR card and 44 ms with four-thread PyTorch reusing equal segment separations. This used ordinary tensors. The same shortcut is invalid on an inverted V, which took 114 ms in PyNEC and 330 ms on the general tensor path. A useful performance test must specify the geometry, outputs and the sequence of requests. These are warm timings. The cost of launching a fresh process matters separately for legacy scripts.

## Why keep PyTorch?

The first CPU comparison made a separate native solver look attractive. It compared ordinary tensor expressions with a compiled loop. The remaining question was whether the rest of PyTorch made a meaningful difference once both programs used the same fast loop.

On an irregular free-space array of 1,024 segments, the direct C++ and NumPy path took 93.74 ms. The PyTorch path using the same kernel took 95.25 ms with the same four assembly workers and one linear algebra thread. Parallelizing the tensor and solve stages brought the latter to 52.05 ms. In that configuration ordinary PyTorch took 649.47 ms and PyNEC took 397.13 ms on its usual single-thread path. These are warm complete jobs through extraction of physical currents. In a [clean reproduction](replay.md) the direct and PyTorch 4 / 1 paths took 98.2 and 107.4 ms. The four-thread operator was again fast at 53.3 ms versus 421.3 ms for PyNEC. The [PyTorch study](pytorch.md) includes single-thread controls and a case with fields.

That removes the strongest performance argument for owning two complete implementations. Use PyTorch as the programming model. Keep the ordinary tensor formulas for coverage, experiments and differentiation. Accelerate specific operations where measurements justify the additional code. Preserve the NumPy implementation as a development control. A cold executable invocation, memory constraints or a requirement to embed in a non-Python application could change this decision.

## What changed my mind

| Prior hypothesis | What the experiments showed | Decision |
| --- | --- | --- |
| A fast compiled matrix fill might require a standalone native solver. | A registered PyTorch operator ran the same inner loop with very similar whole-solve times. Its tiled reverse pass saved much less tensor data but took longer. | Build one PyTorch solver with a narrow extension. Keep ordinary autograd and measure full design iterations. |
| A general optimizing graph might be necessary. | A small dependency table, a reusable factorization, a port basis and one block partition accounted for most of the demonstrated gains. | Implement those objects first. Retain an ordered execution log to protect NEC semantics. |
| Improving integration should improve compatibility. | Six-point quadrature after analytic subtraction performed far better than the legacy rule on the scalar integral test, yet missed the strict entrywise matrix target on every eligible deck. | Select the numerical formulation explicitly. Use the historical rule for comparison with historical engines. |
| Matrix factorization should dominate. | It dominates the large free-space cases. Ground interactions, field sampling, Python overhead or factorization each dominated at other sizes. | Measure end-to-end workloads, including requested observations. |
| GPU batching is the obvious first acceleration. | On CPU, exploiting repeated segment separations changed the cost of a 1,000-shape sweep more than batching all pairs. GPU hardware was unavailable. | First express and remove redundant work. Preserve a path to a measured GPU experiment. |
| A correct gradient follows from a correct solve. | The adjoint and automatic derivatives agree locally. At a historical approximation boundary both can describe the wrong change for a finite design step. | Define a smooth design mode and replay candidates through the compatibility solver. |

## Three experiments with consequences for the design

### 1. The old matrix is a poor public definition of impedance

On the 21-segment dipole, the linear solve returns expansion coefficients. A sparse map recovers the physical center currents. The historical matrix uses a tested electric field and a voltage divided by physical segment length. Its entries are not port impedances. Symmetrizing that matrix on an assumption of reciprocity would change the answer.

Expose two separate interfaces. The first is an expert view of the linear system, with its normalization and the maps between coefficients, currents and sources. The second returns physically meaningful port quantities. Reciprocity tests belong at the latter boundary. [Derivation and validation](numerics.md)

The [network-fed example 5](../benchmarks/networks/free/manual5.nec) sharpens that distinction. The source draws about 23.62 mA and the driven wire carries only 2.94 mA on that segment. Both currents need names and units in the API. Precomputing its 12 terminal responses and field columns let PyTorch sweep 101 terminations in 4.24 ms including preparation, versus 47.81 ms using one persistent PyNEC context. The operator accelerated preparation only. Ordinary tensors alone took 14.66 ms. A single termination favored PyNEC, 1.92 ms to 3.13 ms on the accelerated path. [PyTorch timings](../benchmarks/results/torch_circuit.csv) and [earlier NumPy control](../benchmarks/results/circuit.csv)

### 2. The most useful cache is a solved subproblem

In a separate experiment with the instrumented reference solver and SciPy, we kept the stationary part of a structure factored. For a generic set of 25 passive rods and one moving driver above a homogeneous half-space, the first solve using a block elimination took 721 ms. Further solves took 76 ms per spacing. The optimized full solve took 718 ms and stock PyNEC took 911 ms. Each timing includes preparing geometry, solving and extracting results. All times are rounded medians across the five spacings.

When we also requested 1,860 field directions, the same warm case took 203 ms. Timing all five positions from scratch, including the first factorization, the improvement over PyNEC was 4.48× through currents and 3.05× with fields. On the smallest free-space example the entire five-position pattern sweep improved by only 1.06×. A workload planner needs to know what the caller intends to observe. [Reuse measurements](performance.md)

### 3. A historical approximation affects both calculus and compression

NEC approximates sufficiently distant wire segments as point elements. The PyNEC default changes formula at one wavelength. We crossed that threshold by moving one dipole relative to another. The predicted change in feed resistance had a small jump. A centered difference at 10 nm indicated about +3,866 Ω/m while the active formula's derivative was about −52 Ω/m. Disabling the cutoff recovered agreement.

In a separate test the same cutoff inflated the numerical rank of a 164 × 164 free-space interaction block from 12 to 92 at a relative singular-value threshold of 1e-6. The port change was just 3.1 μΩ. An approximation that appears harmless at the port can make both gradient-based optimization and acceleration harder. [Gradient data](../benchmarks/results/boundaries.csv) and [rank data](../benchmarks/results/cutoff.csv)

## What compatibility means after this study

Five different tests protect different promises.

1. **Deck interpretation.** Card order, persistent state, execution boundaries, tag-relative selection and printed result order. A sweep followed by a later pattern request is a useful counterexample to grouping results by array length.
2. **Numerical parity.** At identical in-memory geometry and physical conventions, compare basis entries, system matrix, sources, coefficients, currents, ports, fields and power. Test complex fields before converting to dB.
3. **Report compatibility.** Compare the textual layout separately. A ten-column coordinate and a printed impedance can have different error budgets. Preserve blanks, signed numbers, exponent widths, section ordering and absolute segment identifiers.
4. **Numerical reliability.** Check residuals, conditioning, quadrature and refinement. The best agreement with a legacy algorithm can require reproducing its finite-precision choices.
5. **Physical credibility.** Check symmetry, scaling, angular integration, conservation and approximations. On a lossless shallow-angle fan, both implementations returned about 1.56 times the input power when integrating the reported gain. At tighter angular sampling the discrepancy persisted.

The [historical example 1 trace](../benchmarks/guide/example1_free.nec) is a small example of all five concerns. A zero-tag wire is fed by absolute segment number. An XQ asks for a solution. A load, charge request and near-field request follow with no new source. The trace produces two solutions and changes the power budget. A parser that takes the last value for each field would lose half the job. The executable trace and [13 published comparisons per serialization](../benchmarks/results/guide.csv) give this behavior a permanent test.

The C++ free-field reader in the reference library accepted 86 fixed-column geometry records with changed values and no error. In the reverse direction the C++ writer comparison matched every one of 68 numeric input rows. For 225,360 pattern rows only one total gain differed, yet more than 50,000 rows differed as complete strings. A signed zero, a component near zero and a nonunique polarization angle have quite different consequences for consumers.

An additional split dipole with a 20 μm axial gap changed its electrical connectivity on a rigid 45° rotation. The reference’s gap threshold for this case behaves like a sum of coordinate distances. It is possible to match continuous electromagnetic quantities to many digits and still get an entirely different antenna from nearly identical records. Test the connection graph before scoring any currents. [Endpoint data](../benchmarks/results/junctions.csv)

The [compatibility evidence](compatibility.md) is strong for the sampled numerical paths. The reader and output path remain prototypes. The study does not certify drop-in compatibility.

## Scope of the evidence

The [64 cases](../benchmarks/inventory.csv) consist of four NEC manual configurations, 20 W4RNL variants and 40 generic cases. They are related by construction. They are not 64 statistically independent validations. The separate manual harness exercises all seven published examples in the reference engine, including capabilities beyond the tensor subset. A [post-development sample](../benchmarks/results/challenge.csv) varied dimensions, frequency, excitations, materials and placement across 12 familiar families. All 192 NumPy comparisons met the same thresholds against PyNEC. The [PyTorch rerun](../benchmarks/results/torch_parity.csv) also passed all 192 with the operator handling 112 cases and ordinary tensors handling 80. They test how the implementation generalizes within the known physics and grammar.

The [NBS measurements](../benchmarks/nbs/README.md) check a different concern. Six reconstructed Yagis missed the published forward gain relative to a folded dipole by 0.03–0.38 dB. Every nominal difference was negative. The three-element H-plane beam was 88.1° wide versus 72° on the range. Assumptions about the feed, site and arrival angle limit what we can conclude. A single gain number hides those differences.

The [PyTorch extension](pytorch.md) reproduced 58 derivatives of the ordinary implementation to within 1.71e−11 relative. Nine circuit derivatives agreed with independent perturbations of the live reference within 9.31e−7 relative. On 256 segments, the accelerated forward pass was much cheaper, but reverse recomputation pushed the combined time from 274 to 294 ms. Use measured cost per optimization step to choose the implementation.

The [design experiments](gradients.md) also changed the recommended test. At the center frequency the optimized Yagi beat the original in all 256 paired ±1% dimension trials. Over 101 frequencies spanning ±10% it won at only 62. A second optimization trained on 11 frequencies and raised the worst sampled realized gain from −4.60 to +5.27 dBi, at the expense of center-frequency gain. Test the objective across the actual operating range.

The [81-case ground sweep](../benchmarks/results/heights.csv) separates angle, clearance and ground method. When a 0.5 m horizontal dipole with a 1 mm radius was 5 mm above the chosen soil at 299.792458 MHz, the simple reflection model predicted −16.16 Ω resistance. The Sommerfeld reference predicted +183.32 Ω. A [separate plane-wave integral](ground.md) gave +183.54 Ω. This check uses the same wire basis and a different ground calculation. It does not establish accuracy at such a small clearance. On a large array, a tiny difference in peak gain coexisted with a 1.41 dB difference in a weak sidelobe direction. All five GN 2 examples remain outside the compatibility count.

The [published 40 m band height sweep](https://udel.edu/~mm/nec5/dipoleHgtSweep.html) adds seven separate geometries with two ground settings. PyNEC reproduced the reported simple-ground impedances to 0.067 Ω. The GN 2 columns differ by up to 19.7 Ω. This comparison needs the precise originating build, ground data and deck before attributing a cause. [Full analysis](ground.md)

All headline comparisons use the generic or published examples. Initial local exploration motivated the fixed-environment question. No personal geometry, private logs or private numerical results are required to reproduce any result reported here.

## Highest-value next experiment

**Run the same public decks under independently pinned Fortran and C executables and through two existing report readers.** Record semantic differences before selecting a compatibility default. This could reverse the decision to use PyNEC as the main numerical reference. A backend fast enough for repeated design, but with a subtly incompatible default, would be expensive to repair after users build around it.

For large models the next experiment should hold the physics fixed, compare an optimized dense solve with block-preconditioned iteration, and measure the crossover including fill, memory, reuse and fields. A third experiment should validate ground against published reference data or measurements across conductivity, frequency and height. See the [release gates](../ROADMAP.md).
