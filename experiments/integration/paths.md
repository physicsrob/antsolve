# Analytical integration of the wire equation

**This study isolates the line integral.** [Antsolve](../../docs/galerkin.md) uses this analytical reduction and adds open-end and junction refinement, a wire-surface correction and a separate series for electrically small pairs. The numbers here compare two integration rules on the earlier reduced line problem. The [line control](study.py) holds the equations and cuts fixed. See the [current predictions and timings](../solvers/default/README.md) for the full solver.

~~~python
from antsolve import Antsolve

solver = DefaultSolver()
~~~

Use `DefaultSolver()` with either [`simulate` or `solve`](../../docs/solver-interface.md). The default result reports `default`. `NEC2()` in compatibility mode retains the historical equations and integration. See [saved calculations](../solvers/checkpoints.md) before reusing a file from an earlier build.

## What changes at the feed?

The tables record the comparison before the earlier implementation was removed. **Edges** denotes the analytical line calculation, recorded as `galerkin_edges` in some files. **Field** denotes the earlier receiver quadrature. The geometry, wire cuts, basis and drive stay fixed throughout each comparison. The independent [wire references](ports.py) integrate in extended precision and solve the projected system in complex double precision. They estimate slopes by moving each dimension at three step sizes.

| At 7.1 MHz, 10 mm separation | Earlier field rule | Analytical edges | Independent |
|---|---:|---:|---:|
| Reactance at 700 mm offset, Ω | −315.790482 | −316.990469 | −316.990469 |
| Change per mm of further travel, Ω/mm | +0.444688 | −0.024495 | −0.024495 |
| Change per mrad at 0.5 mrad tilt, Ω/mrad | +29.33389 | +24.59593 | +24.59593 |

Across [17 port controls and 27 slopes](evidence/path-ports.csv) the largest discrepancy for analytical edges was 2.58 × 10⁻⁹ Ω in complex impedance, 3.69 × 10⁻⁸ Ω/mm for translation or resizing and 5.66 × 10⁻¹⁰ Ω/mrad for rotation. The [original data](evidence/ports.csv) include the independent values and how much they changed under refinement.

## Ground and the 1981 Guide 10 monopole

[Guide 10](../../compatibility/models/free/guide10.nec) saves a system of six 30 m radials 10 mm above soil. It then adds a 7.5 m monopole and excites the first segment. At 10 MHz, the two methods disagree by **0.232 Ω** at the feed, the largest change in the program inventory. Independently integrating the soil correction for all 6,084 ordered pairs gives **75.894886 + j19.011693 Ω**. Analytical edges agree to all six decimal places.

### Isolate the ground term

[Exchange one contribution at a time](evidence/path-exchange.csv) in the same 78-segment system. Replacing just the direct field shifts the impedance by 1.72 × 10⁻⁹ Ω. Replacing just the constant image shifts it by 1.25 × 10⁻¹⁰ Ω. Replacing just the remaining soil correction recovers the complete change to within 2 × 10⁻⁹ Ω. For each unmixed method the saved radial system and the full calculation agree within 10⁻⁹ Ω.

The direct field of a radial on itself is large. In the field method, its magnitude helps set the stopping tolerance of the historical ROM2 integral of the soil correction. A small correction can pass that test even when the correction itself needs more samples. Increasing receiver order alone leaves the source tolerance in place.

For the table branch, Galerkin integrates the same SOMNEC interpolant. It splits the source wherever the interpolation stencil changes, resolves the rapid rotation of the radial and azimuthal components near the image axis, and integrates each piece with Gauss quadrature. The receiver gets extra cuts near the [crossings of the stencil boundaries](corrections.md#images-and-quadrature-boundaries) with the source ends. These controls isolate the existing Norton field beyond the table switch. [Antsolve](../solvers/default/spectrum.md) now replaces this approximation for elevated wire pairs.

### Check one radial, then all 78 segments

[A one-dimensional check](overlap.py) uses the horizontal geometry. At fixed `x = center separation + s − t` the field depends only on `x`. Integrate the products of the two sinusoidal bases exactly on the overlap of the intervals, then integrate over `x` by substituting `x = a sinh(y)`. This gives a one-dimensional reference with separate Lagrange interpolation of the same soil table. For a radial against itself the constant–constant entry of the soil correction is 26.46011370 + j83.59059303 Ω.

[The full check](guide_reference.py) separately evaluates all nine entries for every ordered pair, including the vertical monopole and the crossings between soil regions. It uses source-aligned coordinates, a hyperbolic change of source variable, Lagrange interpolation and adaptive bisection of the receiving interval. The Norton check uses the ground wave routine for `RP 1` and the point image field. The trial currents, feed, direct field and constant image come from the field calculation. Both checks use the same SOMNEC data. They test the numerical integration on this mesh, with no claim about the accuracy of the physical soil model.

| Method | Order | Largest error in nine self entries of one radial, Ω | Full feed Z, Ω | Absolute feed difference, Ω |
|---|---:|---:|---:|---:|
| Field | 12 | 0.1181 | 75.969198 + j19.231672 | 0.2322 |
| Field | 24 | 0.0892 | 75.980842 + j19.317909 | 0.3181 |
| Edges | 8 | 9.92 × 10⁻⁹ | 75.894886 + j19.011693 | 9.4 × 10⁻⁹ |
| Edges | 12 | 9.69 × 10⁻⁹ | 75.894886 + j19.011693 | 1.5 × 10⁻⁸ |
| Edges | 16 | 9.69 × 10⁻⁹ | 75.894886 + j19.011693 | 7.4 × 10⁻⁹ |

[Full order sweep](evidence/path-guide.csv). The field order controls receiver integration. The edge order also controls source quadrature across the soil table. Increasing the [independent source order](evidence/path-independent.csv) from 12 to 18 and tightening the receiver tolerance from 10⁻⁸ to 10⁻¹⁰ Ω per panel moved the feed by 1.04 × 10⁻⁸ Ω. Differences of this size include the listing's rounded cubic coefficient. They give little basis for ranking the edge orders.

### Differentiate the full monopole

At fixed frequency, move the monopole and all six radials vertically together. Then change all wire radii together. Each partial below includes the basis, direct, image and soil terms and the feed solve. [Eight independent solves](evidence/path-guide-gradients.csv) at ±20 and ±5 µm give two centered differences per variable. The last column uses Richardson extrapolation to remove the leading step error.

| Local derivative at 10 MHz | Edges, Ω/mm | Independent, Ω/mm |
|---|---:|---:|
| Resistance with height | +0.011008307 | +0.011008307 |
| Reactance with height | −1.304523527 | −1.304523528 |
| Resistance with radius | −1.595941124 | −1.595941130 |
| Reactance with radius | +2.472298035 | +2.472298028 |

The largest discrepancy was 6.73 × 10⁻⁹ Ω/mm. These are local slopes at a height of 10 mm and wire radius of 3 mm. The [regression tests](../../tests/test_galerkin_corrections.py) also check all nine entries of selected interactions and the derivatives at two stencil crossings. This catches errors that could cancel at the feed.

### Check the other branches

Compare just the ground contribution after projection into the wire basis. This keeps large direct terms out of the denominator. The [reference controls](ground_controls.py) use independent numerical integration for oblique wires and a screened ground. The horizontal soil controls use the overlap method for the distributed field and separately integrate the lumped Norton source.

| Control | Field relative error | Edges relative error |
|---|---:|---:|
| Oblique wire, GN 0 | 6.33 × 10⁻¹⁵ | 5.28 × 10⁻¹¹ |
| Screen rim, GN 0 | 4.12 × 10⁻¹⁵ | 4.65 × 10⁻¹² |
| Horizontal wire at 0.24 λ, GN 2 | 7.22 × 10⁻⁵ | 2.11 × 10⁻¹⁰ |
| Horizontal wire at 0.46 λ, GN 2 | 4.54 × 10⁻⁵ | 1.37 × 10⁻¹⁰ |
| Horizontal wire at 0.58 λ, GN 2 | 2.94 × 10⁻⁷ | 7.55 × 10⁻¹⁵ |

[Matrix errors](evidence/path-ground.csv) use the Frobenius norm. Increasing the independent order from 24 to 36 changed each matrix by less than 7 × 10⁻¹⁵ in this norm. Both methods did well on GN 0. The field rule was closer to the reference there. The edges rule explicitly splits at the solver's near-axis convention.

[An unequal-radius elbow](../../tests/test_solver_combinations.py) combines a load, `EK` and `KH` with either a radial screen or Sommerfeld ground. We recomputed the field matrix at receiver order 28 with ROM2 tolerance 10⁻⁸. Both the tested matrices and the driven currents agreed to within 5 × 10⁻¹⁰ in relative norm. [Moving both radii and translating the elbow](evidence/path-gradients.csv) checks resistance, reactance and loss. For 18 partial derivatives the maximum difference from centered differences was 5.8 × 10⁻⁸, scaled by the larger of one and the control magnitude in the recorded units. Forward and reverse differentiation agreed within 3.4 × 10⁻¹² on the same scale over six directional checks.

## Existing programs and saved calculations

The archived [program comparison](evidence/path-decks.csv) checks the parsed program, action order, report structure, source and observation locations, saved systems, plots and finite results. It records numerical differences between the two Galerkin methods. Differences measure sensitivity to the integration method. The reference integrals above address accuracy.

| Cuts within each reported wire segment | Programs completed by both | Actions | Port readings | Largest change in Z |
|---|---:|---:|---:|---:|
| 1 | 87 / 87 | 171 | 128 | 0.2322 Ω |
| 2 | 86 / 87 | 170 | 126 | 0.04184 Ω |
| 3, just the crossing case | 1 / 1 | 1 | 2 | 1.94 × 10⁻¹⁰ Ω |

Both methods reject bisection of `public/udel-wire08` because it introduces a new contact at an unconnected crossing. Guide 10 produced the largest change at both resolutions. With that program excluded, the maximum changes are 5.12 × 10⁻⁶ Ω on the original cuts and 6.87 × 10⁻⁷ Ω on the bisected cuts. The [separate solver replay](../solvers/replay.py) reproduces the [recorded outcomes](../solvers/replay.csv) of all 113 programs and 274 actions with Galerkin, including fresh independent solves for individual results. The two inventories overlap.

[Restart tests](../../tests/test_solver_extension.py) save a close pair with 14 segments and add a three-segment conductor. Each existing wire pair retains its own integration points, even where a new source changes the field rapidly. For a slender addition, `KH`, `EK` and two finite grounds, Galerkin factors only a three-equation Schur complement after assembling the extended matrix. We check the currents and impedances against a fresh solve. A changed connection or an existing wire-to-patch grid can still require replacing old equations.

## Optimizing a Yagi

The [optimizer run](evidence/path-yagi.json) starts from the [14-element design](../../examples/yagi_rejection.py). It recomputes the objective at three positive and three negative displacements per dimension. Both extrapolated difference estimates agree with all 26 derivatives within 1.6 × 10⁻⁸ relative error. The search took 49 objective evaluations and reproduced the [earlier study's](evidence/yagi.json) cut lengths and positions after rounding to millimetres.

For the [rounded design](evidence/rounded.nec), the 322-segment sweep at 41 frequencies from 430 to 440 MHz and 181 rear directions gave a minimum rejection of **28.51 dB**, minimum realized forward gain of **16.34 dBi** and maximum 50 Ω SWR of **1.32**. The largest difference from the earlier field rule in all 7,421 rejection samples was 4.35 × 10⁻⁸ dB. The [Fortran comparison](README.md#from-a-gradient-to-a-cut-list) used the same rounded conductors.

The [six nominal NBS TN 688 Yagis](evidence/path-measurements.csv) provide a separate comparison with measurements. Each method computes its own reference dipole. The predicted relative gains differed by less than 3 × 10⁻¹² dB. Both methods fell short of the measured gains by 0.270 dB on average, with a maximum discrepancy of 0.395 dB. See [the range study](../../compatibility/validation/nbs.py) for the beam cuts and normalization.

## CPU cost

[Seven repetitions](evidence/path-time.jsonl) in a fresh process per case, method and mode. Each timing is median CPU time for a warm objective, including the solve. The gradient column includes both passes. Peak RSS is for the gradient process, including imports and one warmup. Tests used one pinned thread on an Intel Core Ultra 5 125H with PyTorch 2.13.0+cpu. The Sommerfeld elbow uses a precomputed table. Other verification jobs were running on separate cores. Absolute times varied with host load.

| Design | Field forward, ms | Edges forward, ms | Field with gradient, ms | Edges with gradient, ms | Peak MiB, field / edges |
|---|---:|---:|---:|---:|---:|
| Sliding pair | 27.4 | 9.7 | 78.7 | 31.2 | 326 / 274 |
| Tilted pair | 30.4 | 19.3 | 86.0 | 47.7 | 324 / 277 |
| Routed feeder | 212.8 | 31.6 | 537.6 | 72.1 | 601 / 293 |
| Elbow, radial screen | 85.5 | 73.9 | 254.8 | 202.9 | 423 / 304 |
| Elbow, Sommerfeld | 110.4 | 98.1 | 305.0 | 294.0 | 498 / 466 |
| Yagi, 266 segments, three frequencies | 4,979 | 660 | 11,329 | 1,311 | 9046 / 866 |

[Whole programs](evidence/path-programs.jsonl) include parsing, ground setup, each requested solve, saved-system handling and requested observations. The table gives medians of three warm runs, excluding text rendering. The reading used to check repeatability is the last result's first feed reactance. The runs used the same single-thread setting.

| Program | Segments | Field, ms | Edges, ms |
|---|---:|---:|---:|
| `wire/kernel` with `EK` and `KH` | 14 | 38 | 49 |
| `network/above_soil` | 42 | 166 | 77 |
| `wire/horizontal_g2` | 41 | 1,597 | 266 |
| `public/funet-tonna` | 361 | 5,975 | 3,399 |
| `public/guide10` | 78 | 37,184 | 35,901 |

On the 14-segment `EK` and `KH` example the field rule finished 11 ms sooner. On Guide 10 the field runs ranged from 36.3 to 63.4 s and the edge runs from 35.2 to 36.9 s. The overlap and host load make the small difference between the medians inconclusive. The gain on this program is the accuracy of the soil integral.

### A gradient over soil

The [horizontal dipole](../../benchmarks/models/horizontal_g2.nec) is 20 m long and 4 m above ground. It uses 41 segments at 7.15 MHz. [Three warm runs](evidence/path-memory.jsonl) measure the feed reactance and its derivatives with respect to height and wire radius, with a precomputed soil table. For this task the field rule is faster for a value and gradient together. The analytical method uses less memory and is faster for the forward calculation.

| Method | Forward, ms | With gradient, ms | Peak MiB with gradient | ∂X/∂height, Ω/m |
|---|---:|---:|---:|---:|
| Field | 1,340 | 2,124 | 1,442 | 3.13715415 |
| Edges, retain all samples | — | 2,302 | 1,164 | 3.13690962 |
| Edges, recompute blocks | 223 | 2,617 | 474 | 3.13690962 |

[Independent integration](soil_dipole.py) gives [3.13690962 Ω/m](evidence/path-dipole.csv). It uses extended precision for the direct and image wires, then integrates the soil term over the one-dimensional overlap. Both analytical edges and the order-28 control give a radius slope of 9.38528898 Ω/mm to eight decimal places.

Recomputing the fields in blocks reduced peak memory by 59% and increased CPU time by 14% compared with retaining all the samples. Both derivatives matched exactly between the edge runs. The solver can reuse the value of an interaction for translated wire pairs. It recomputes the derivatives for each pair from its own coordinates, so the wires can move independently. The control runs the same integral on all pairs and retains the samples. It is available in the benchmark.

## Limits

The [follow-up study](../solvers/validation/README.md) checks how much error remains when the integral is resolved. It includes direct comparisons against wire work, reciprocity and measurements.

* **Local power remains unresolved.** On the aligned doublet the [passive box](evidence/path-power.csv) around the upper bends still has 60.78 µW flowing out of it, with 178.84 µW supplied to the antenna. Both methods balance total radiated and accepted power to within 1 pW. Resolving the wire integrals preserves the [local discrepancy](../galerkin/flux.md).
* **Fix the mesh for differentiation.** The first variation suffices for one backward pass. [Curvature](../../tests/test_galerkin_paths.py) needs the full angular dependence, even at exactly parallel wires. PyTorch recomputes it when a derivative graph is requested. Forward differentiation also uses the full expression. These paths can use more memory. A changed contact, tangency to a discontinuous branch or a change of segmentation can invalidate a gradient.
* **The scope here is the line potential.** Subsequent [physical validation](../solvers/default/README.md) tests the complete solver on the passive bend, tapers, small loops and mixed geometry.

[Mathematical notes on the corrections](corrections.md) · [Reduced-kernel derivation](derivation.md) · [Analytical edges at bends](lines.md)

## Reproduce

### While editing

Run from a checkout in the PyTorch test environment. These three tests cover 17 feed impedances, 27 geometry slopes, two moving soil boundaries and the derivative of the 529-pair soil calculation. They take about six seconds here, including startup.

~~~sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest \
    tests.test_galerkin_paths.IntegrationMode.test_ports_and_slopes_against_independent_wire_integrals \
    tests.test_galerkin_corrections.GroundTerms.test_moving_a_stencil_across_a_source_end \
    tests.test_galerkin_corrections.GroundTerms.test_soil_recomputed_in_small_blocks_keeps_the_gradient
~~~

### Recheck the line calculation and shared interface

All input data are local. These commands measure the current implementation. The [original results](evidence/) include comparisons with the retired field rule. For the two-implementation scripts and original column names use the comparison snapshot `7090314`. The port and dipole references need NumPy with extended precision. The independent monopole slopes and optimizer each take several minutes.

~~~sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest tests.test_galerkin_paths tests.test_galerkin_corrections tests.test_solver_extension
python -m experiments.solvers.replay --check
python -m experiments.integration.line_systems --installed > path-ports.csv
python -m experiments.integration.ground_controls > path-ground.csv
python -m experiments.integration.ground_controls --guide > path-guide.csv
python -m experiments.integration.guide_reference > path-independent.csv
python -m experiments.integration.guide_reference --slopes > path-guide-gradients.csv
python -m experiments.integration.soil_dipole > path-dipole.csv
python -m experiments.integration.derivative_controls > path-gradients.csv
python -m experiments.solvers.coverage --check
python -m experiments.solvers.coverage --refined --check
python -m compatibility.validation.nbs --check
python -m experiments.integration.power > path-power.csv
python -m experiments.integration.yagi > path-yagi.json
python -m experiments.integration.benchmark --repeat 7 \
    offset tilted routed screen sommerfeld yagi > path-time.jsonl
python -m experiments.integration.benchmark --repeat 3 soil-dipole > path-memory.jsonl
python -m experiments.integration.benchmark --repeat 3 \
    wire/kernel network/above_soil wire/horizontal_g2 public/funet-tonna public/guide10 \
    > path-programs.jsonl
~~~

The recorded timings used `taskset -c 4`. For a new comparison, reserve a quiet period for the timing commands. Run [historical verification](../../docs/release.md) once on a fixed candidate in a separate checkout, so later edits cannot invalidate a long replay. For an independent evaluation of the rounded conductors use `python -m experiments.integration.fortran .build/reference` with the [local NEC2DX build](../../compatibility/fortran/README.md).
