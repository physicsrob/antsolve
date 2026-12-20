# Deferred physics research log

**Status, December 2026.** Modern is the default. The two solvers share the [installed interface](../../docs/solver-interface.md). Preserve the original behavior and failures in compatibility mode. Assess physical predictions against measurements, independent equations and conservation laws. The [decision to switch](../../docs/galerkin.md) is separate from the [independent 99% compatibility target](../../ROADMAP.md#how-to-measure-99).

## Which questions remain open?

The [physics studies](../../research/physics/README.md) develop candidate
equations and tests for these questions. The [joint study](../../research/physics/joint.md)
asks how conducting wires, metal surfaces and dielectric solids interact.
Its [first experiment](../../research/physics/first-experiment.md) uses the
unloaded antenna field to predict a material sensitivity before introducing
the dielectric.

* [Wire ends and bends](../../experiments/solvers/modern/README.md#feeder-and-bends). Modern resolves the ends locally and tests the wire equation over each interval. Check power at both ends of a feed line and the effect of [moving real conductors](../../experiments/solvers/modern/README.md#would-a-wider-feed-line-raise-the-resistance). The next physical comparison should include the bend radius, terminal geometry and fixture.
* [Steps and loops](../../experiments/solvers/modern/README.md#radius-steps-and-small-loops). The newer calculation passes the transfer, power and translation checks. Compare the step with a resolved surface and real loop losses with measurements. Reciprocity alone cannot determine the correct junction capacitance.
* [Close parallel conductors](../../experiments/solvers/modern/README.md#closely-spaced-line). Resolve current around each circumference and use the open-line slope to check whether the added freedom removes the observed bias. Changing the longitudinal mesh alone can leave a large error intact.
* [Wire contacts](../../experiments/solvers/modern/README.md#wire-on-a-box) and [open reflectors](../../experiments/solvers/modern/README.md#open-reflector). Keep track of source work and radiation as well as the measured input admittance. Compare a surface current basis with continuous normal current at edges and a resolved feed attachment. The installed solver warns about both geometries.
* [Soil](../../experiments/solvers/modern/README.md#horizontal-dipole-over-ground). Modern uses a spectral calculation for elevated wires with Sommerfeld ground. Check observations, grazing paths, the transition near the surface and power entering the ground independently.

The [original analytical Galerkin study](../../experiments/solvers/validation/README.md) records the failure cases that motivated this work. The entries below preserve earlier results to make regressions recognizable.

For manual citations below, the first page range is printed and the second is the PDF page number in [the supplied edition](README.md). Burke usually compares NEC-4 and 5. A failure of NEC-4 is a hypothesis to test in NEC-2. The [version notes](history.md) identify known differences. The [Fortran](evidence/nec2d.csv) and [PyNEC](evidence/pynec.csv) records are independent observations on the same protocol.

## How to evaluate a change later

1. **Freeze two records.** Preserve the complete original NEC-2 job, executable identity and expected report. Separately specify the physical geometry, feed reference plane, matching, excitation, material and observation quantities. A change in the physics branch must leave the legacy run reproducible.
2. **Declare the prediction before running.** Choose a signed bias or failure curve, an independent comparator and a well-behaved control. Keep at least one geometry and one parameter interval unused during tuning. Published examples and the probes here are already known.
3. **Test the measurement.** Double angular resolution, halve finite-difference steps and repeat with three or more wire or surface meshes. Keep the physical gap fixed in at least one sequence. Report any simultaneous changes in radius ratio, segmentation or feed. Do not extrapolate a nonmonotone sequence through instability.
4. **Score the right quantity.** Use signed R, X, G and B at the source, physical currents aligned by position, and complex E and H in a common frame. Use watts or linear gain for power. Near zero give absolute errors and the precision floor. For lossy ground, upper-hemisphere radiation can legitimately fall below input power.
5. **Make a decision.** Proposed first screening rule for a future method is to halve a material discrepancy on withheld cases, with remaining change under mesh and observation refinement less than a quarter of that improvement. Preserve the controls within their established numerical uncertainty. If an independent reference cannot resolve the difference, keep the result undecided. These engineering screens are separate from compatibility tolerances.

## First investigations after the freeze

### Can the wire equations reduce mesh sensitivity?

The [literature review](mesh/formulation.md) connects Burke's unequal-segment dipoles to the [work between NEC-2 test points](mesh/theory.md#what-the-integrals-show). The [checkout study](../../experiments/galerkin/README.md) compared point matching with integrated testing on the same current functions and cuts. Moving cuts beside the drive on the 24/3 dipole changed impedance by 3.33% and 0.0010% respectively. With the reduced kernel, the ranking against a cylindrical reference reversed on finer meshes. Galerkin testing alone does not settle the end condition or kernel.

**Promising straight-wire candidate.** The [matched zero-tip sinusoidal cylinder](../../experiments/galerkin/rims.md) with extra resolution at the ends stayed within 0.053% of the independent cylinder impedance at seven frequencies on the 64/6 mesh. This is numerical agreement for a single idealized open sheet and a fixed impressed field. The [parallel pair](../../experiments/galerkin/pair_reference.md) still excludes nonuniform current around the wires.

**Rounded bends and branches.** In the [sharp 5 cm doublet control](../../experiments/galerkin/flux.md), the apparent 61 µW surplus around the upper bends persisted despite global balance within 1 pW. The [surface follow-up](../../experiments/bends/README.md) specified finite radii and changed the drive to fit on straight metal. On those shapes, a single angular harmonic plus hoop current captured most of the port change. The tightest elbow needed further angular resolution locally. The [independent triangle calculation](../../experiments/bends/triangles.md) supports the direction and scale of the correction. It also exposed how changing the cross-section affects absolute impedance. The sharp deck and the rounded metal remain separate problems.

**A geometric control.** Inscribing a 16-sided polygon in the 1 mm circular conductor produced a 3.72 Ω reactance difference between the two calculations. A [predeclared change in radius](../../experiments/bends/radius.md) based on the logarithmic capacity of the polygon reduced this to 0.15 Ω. Changing resolution on a fixed polygon and approximating the circle with more sides answer different questions. Preserve the actual dimensions when comparing methods.

**Next mesh test.** In the [straight-arm intervention](../../experiments/bends/transition.md) a one-cut change improved a chosen power check by 90% and worsened the largest sampled discrepancy by 52%. The [lower elbow field](../../experiments/bends/boundary.md) improved more when adding panels to the drive than to the elbow itself. Compare local refinement, refinement of the neighbor and a redistribution at the same cost. Reserve displaced measurements for an independent final check. Alongside impedance, track the complex pattern, [individual derivative components and arm interchange](../../experiments/bends/sensitivity.md). Keep the mesh fixed for the derivative. The package and NEC-2 controls remain unchanged.

### Do correct load measurements imply a correct power balance?

The [series impedance experiment](../../experiments/solvers/loading.md) checks an off-center load by separately terminating an unloaded antenna. A [three-branch case](../../tests/test_solver_termination.py) adds unequal cuts and a load across the drive. Both wire methods pass the circuit checks. For an unevenly cut loaded dipole, integrated radiation plus load dissipation reaches 104.97% of accepted power with NEC-2 and 100.0007% with the earlier Galerkin method. Track the circuit identity, global residual and [local fields](../../tests/test_solver_measurements.py) separately when changing the wire equation.

The [perfect-ground control](../../experiments/solvers/ground.md) compares a separate mirror antenna and checks the boundary fields. For homogeneous soil the reflected center-ray approximation leaves a relative matrix asymmetry of about 9.3 × 10⁻⁷ on the oblique-wire fixture. [Exchanging the ports](../../experiments/solvers/ground.md#what-the-two-ports-see) changes the coarse transfer impedance by 2.28% with NEC-2 and 0.0146% with integrated testing. Both differences shrink with refinement. A conservation check over soil also needs the actual downward power flux. The upper-hemisphere integral alone omits it.

### Radius steps and close conductors

**Earlier Galerkin result.** On the [single-step control](../../experiments/solvers/validation/README.md#one-step-away-from-the-source) at 300 MHz with `EK`, exchanging two ports gave a 17.31% discrepancy three intervals beyond the driven interval. With ordinary wires the same check passed. On the [stepped PEC tapers](../../experiments/solvers/validation/README.md#stepped-tubing-and-reciprocity), the nonreciprocal matrix component accounts for almost all the energy defect. On the 21-segment single step, [the separate junction potentials](../../experiments/solvers/validation/README.md#the-potential-at-the-step) account for nearly all the transfer error. Check the joint potential and radius exchange against a resolved step before adopting any correction.

**Checkout result.** A [three-leg test](../../experiments/solvers/radii.md) distinguishes charge continuity at a joint from reciprocity of the wire interaction. On the doublet with 0.7 mm arms and 1 mm feeder, symmetrizing the matrix alone balanced total power but left 76.7 Ω of change from 25 to 100 pieces. Using one potential at the joint reduced that change to 2.53 Ω. Independent integration checks the reduced equation. The next physical comparison still needs a resolved junction and a specified feed.

**Direct NEC-2 concern.** §2.1, pp. 3–10 / 5–12, figs. 2.1.1–7, and [Burke on 4.1](https://aces-society.org/includes/downloadpaper.php?nf=dca3f1a86f4562e02a674f98a08590aa&of=60) identify inaccurate radius transitions. Thin-wire models also restrict variation of current around the circumference. A smaller segment cannot recover a missing angular degree of freedom.

- Start from the [taper and parallel-line probes](README.md#open-two-wire-line). Preserve the W4RNL study's original metal, geometry and frequency alongside uniform-radius and PEC controls. Isolate a *single* step away from the source, then move it toward the feed. Compare with a resolved closed-cylinder surface model or a measured impedance sweep with specified junction and gap. The literature's Leeson substitute is a modeling alternative, never a measurement.
- For the line, check that the last two slope estimates differ by less than 0.1%, the last two meshes by less than 1% and common-mode leakage by less than 10⁻⁵. Repeat at a second electrical length and change the termination geometry to bound end effects. Compare spacing/diameter 1.1 against 10 and reserve intermediate spacings. Try a cylinder surface reference with independent axial and azimuthal refinement before attributing the difference to the wire kernel.
- Appendix A, pp. 51–54 / 53–56, figs. A.1–7, offers a separate check of a segment potential at radial distances a, 3a, 10a, 100a and displaced axial points. Hold evaluation position and normalization fixed. A better self term alone cannot establish a better terminal result.

### Ladder line on a doublet

**A lossless doublet can pass the historical comparison while failing power balance.** In this [25-segment deck](evidence/doublet.nec), the antenna system accepts 114.62 µW from the source and the far-field integral gives 185.76 µW, or **162.07%**. The [1981 reconstruction](../printed/README.md), [NEC2DX](../fortran/README.md) and NEC-Neo all print an average power gain of 1.62072 over 4π and a budget efficiency of 100.00%. The budget and [Solution.radiated](../../necneo/results.py) subtract modeled losses from input power. Those losses are zero here. A straight 20 m dipole with 101 segments and a center drive gives 99.997% by integration.

**Connection.** Two 10 m arms run in opposite x directions at z = 15 m. Their inner ends are separated along y by the line spacing. Each joins one 14 m feeder conductor directly. A single driven segment spans the two lower ends. Connecting the upper ends to one another would short the two terminals. All wires are perfectly conducting with 1 mm radius in free space at 7.1 MHz. Use the ordinary thin-wire kernel and a 1 V peak `EX 0` source. The failing deck uses 5 cm spacing, a 5 cm source segment and 2 m segments elsewhere.

[Cebik, *Modeling Loads and Transmission Lines*, part 3, §A](https://antenna2.github.io/cebik/content/load/loadtl3.html) distinguishes the short source wire from the short segments on either side of each antenna bend. His suggested length ratio of about 2:1 or closer at a bend is a modeling guideline. The [NEC-2 guide, §II.1, pp. 3–6](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=11) discusses shared endpoints, matching segment boundaries on parallel wires and limits on short segments at bends. Burke §2.1, p. 7 / 9, removes the end connections in his [open-line probe](README.md#open-two-wire-line) to separate spacing effects from termination errors. Our spacings are 25 and 50 wire diameters. These results alone cannot identify the underlying error.

**Does placement matter at fixed segment count?** Hold the spacing and source length at 10 cm. A 1 m mesh on the arms and feeders gives 122.82%. Starting from that mesh, replace the nearest 2 m at a selected end by successive lengths of 10, 20, 40, 60 and 70 cm going away from the bend. At the antenna, refine both the arms and the feeder. At the source, refine only the feeder. Keep the two feeder meshes aligned. For each row the uniform control has exactly the same number of segments on each conductor as its tapered counterpart.

| Ends refined | Segments per arm / per feeder wire | Uniform power ratio | Tapered power ratio |
| --- | ---: | ---: | ---: |
| Antenna | 13 / 17 | 117.60% | 101.37% |
| Source | 10 / 17 | 122.40% | 116.37% |
| Both | 13 / 20 | 117.15% | 96.04% |

**Near unity alone cannot validate an impedance.** The antenna-only taper gives 342 − j1101 Ω. With uniform 10 cm segments everywhere the result is 365 − j1159 Ω and 94.63%. Further uniform refinement of the arms and feeder to 201 / 281 gives 368 − j1167 Ω and 93.85%. Moving the lower end 3 m in +x at fixed line length gives 93.84% on that mesh. Preserve these as sensitivity checks. Before trusting a future improvement, check power, impedance and pattern stability together and seek an independent feed reference. Use a lossless free-space copy for this check. Over real ground, power can enter the earth.

**Reproduce the [measurements](evidence/ladder.csv).** Run the [probe](ladder.py) from the repository root with `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -m compatibility.validation.ladder`. Append `--build .build` to include both local Fortran builds. Columns `pct_1981` and `pct_dx` are 100 times the full-sphere average power gain from `RP 0 91 181 1002 0 0 2 2` on a 2° grid. The 1981 build has a 300-segment limit. Blank cells indicate omitted runs.

For an independent angular integration use both polarizations of the unrounded NEC-Neo fields. Divide ∫(|rEθ|² + |rEφ|²) dΩ / (2η₀) by ½ Re(V I*) at the source. This is the full-sphere mean of **linear power gain**, the [average gain test](https://antenna2.github.io/cebik/content/amod/amod20.html). The `pct_12` and `pct_24` columns use 12 and 24 Gauss–Legendre points in cos θ and twice as many equally spaced azimuths without a duplicate endpoint. They agree to the displayed precision. The Fortran averages differ from the field integral by less than 0.006 percentage points.

### Local power balance at the feeder bends

**An apparently good global balance can hide opposing local errors.** On the 20 m doublet with 10 cm feeder spacing, halving the segments at both ends of the line and at the arm junctions twice gives 99.94% globally. The region where the feeder joins the arms appears to supply an extra 3.31 µW. The source region passes on 4.09 µW less than the accepted power. The other regions contribute about +0.71 µW. Another halving changes the impedance by 31 Ω and the global ratio drops to 95.99%.

For a single excitation and frequency, request `NE` then `NH` on identical Cartesian grids. Use the unrounded [complex field samples](../../docs/backend.md#field-requests) from the same solution. The two requests can occur in separate results.

```python
import numpy as np

e, h = [o for result in run.results for o in result.observations]
assert (e.grid.kind, h.grid.kind) == ("NE", "NH")
np.testing.assert_array_equal(e.points, h.points)
watts_per_m2 = 0.5 * np.cross(e.values, h.values.conj()).real
```

The time-averaged Poynting vector can be large along a healthy feeder. Integrate its **outward normal component over every face**, including both ends. In free space a region containing only passive, perfectly conducting wire should give zero net real power. In the box containing the drive, subtract accepted power. Account for any dissipated power in a lossy model. See [King, Fikioris and Mack, §1.3, equations 1.13–1.20](https://assets.cambridge.org/97805214/31071/excerpt/9780521431071_excerpt.pdf#page=5).

**Experiment.** Start from 1 m segments on the arms and line. Each step bisects the two arm segments next to the junctions and both end segments of each feeder conductor. Keep the 10 cm bridge, drive and geometry fixed. The junction and source each sit inside a 1 m cube. Three more adjoining boxes enclose the remaining feeder and the two arms. The [measurements](evidence/local-power.csv) give the following outward discrepancies in µW.

| Segments | Length next to bend | Far / input | Junction | Source | Feeder | Arms combined |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 49 | 100 cm | 122.82% | +30.85 | −0.31 | −0.23 | −5.65 |
| 55 | 50 cm | 109.51% | +12.34 | −1.55 | −0.01 | +0.43 |
| 61 | 25 cm | 99.94% | +3.31 | −4.09 | +0.02 | +0.69 |
| 67 | 12.5 cm | 95.99% | +0.99 | −6.59 | +0.02 | +0.66 |
| 73 | 6.25 cm | 95.04% | +0.87 | −7.56 | +0.02 | +0.65 |

**Checks.** Run the [research script](local_power.py) with `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -m compatibility.validation.local_power`. The faces crossing wires exclude the 1 mm radius PEC interiors. The integration uses polar angle and log radius there to resolve the fields close to the wires. Doubling the quadrature order from 8 to 16 changed each listed regional result by less than 0.002 µW. At order 16 the sum of outward fluxes agreed with the independently integrated far field within 0.00014 µW. Opposite faces shared between boxes cancel in this sum, so also check individual regions under quadrature refinement. Varying the junction cube side from 0.5 to 1.5 m preserved the surplus on the 49-, 61- and 73-segment meshes. Its magnitude depends on the boundary.

**Pointwise test on a perfect electric conductor (PEC).** Away from an impressed field, both components of the total electric field tangent to the metal must vanish. This follows from [the PEC boundary condition, equation 1.14](https://assets.cambridge.org/97805214/31071/excerpt/9780521431071_excerpt.pdf#page=6). It also implies zero normal real power flux there. The converse need not hold.

Append `--surface` to the command above for [two fixed probes](evidence/pec-surface.csv). On the arm the point is (0.2, 0.05, 15.001) m with outward normal +z. On the feeder it is (0.001, 0.05, 8.25) m with outward normal +x. Approach each surface from 1 µm and 10 nm outside and evaluate at the nominal 1 mm radius. Only the surface limit is required to satisfy the boundary condition. The 61-segment feeder sample has a normal real flux of −3.1 × 10⁻⁹ W/m². The field along the wire is 1.74 µV/m, yet the field tangent around its circumference is 0.930 V/m. Both components have the same physical target of zero.

**Implication for refinement.** Keep the physical residuals and the numerical integration checks separate. The [thin-wire model](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=11) represents axial current and cannot resolve its variation around the circumference. These probes test the returned fields against the ideal physical cylinder. They do not establish the cause of a discrepancy or guarantee that shorter segments can remove it. Track the signed balance of each region as well as the sum. Report a persistent discrepancy when refinement stops helping. Keep the source geometry fixed and preserve the original mesh in compatibility runs.

### Can local physics tests select a better mesh?

**Earlier analytical Galerkin follow-up.** [Clipped wire work and direct exterior integration](../../experiments/solvers/validation/README.md#power-at-both-ends-of-a-feed-line) agree within 0.019 µW on the 27 boxes. Grading at both ends reduced the worst sampled power residual by more than half in four prespecified comparisons on an asymmetric feeder. The [independent cylinder checks](../../experiments/solvers/modern/README.md#eight-predictions) followed. Mesh selection remains a separate operation.

**Use them to locate discrepancies. Verify a proposed change by solving again.** In the [five-antenna comparison](mesh/results.md) we fixed the predictions before trying every allowed single group and pair of groups. The largest tangential field picked open tips on every antenna. On the 10 cm doublet this was the worst of 24 equal-cost choices. The absolute surface power-flow test picked the best choice there and the worst on three other antennas.

[Direct integration of the wire equation](mesh/theory.md#what-the-integrals-show) on that doublet attributes +25.75 µW to variation between test points on the first metre of each arm combined. The lower feeder contributes +14.67 µW, nearly canceled by −15.10 µW on the driven span. These are signed terms in the numerical power balance. A [physical box](mesh/cuts.md) tests a different spatial region. Its answer can depend strongly on the cut.

At a second frequency the [signed-work rule](mesh/signed.md) nominated four best first splits on the same five geometries. [Repeating the decision](mesh/repeat.md) worsened four of five balances. The [source controls](mesh/drive.md) also show that a uniform sequence around one unsplit source can lead away from good power balance. Retain drive geometry, the voltage profile, and the numerical mapping of the drive for every future comparison.

**Deferred test.** Establish an independent physical reference for a feed of specified extent. Compare impedance at the same reference plane, complex field patterns and regional power across independent mesh sequences. Test both the dipole and the feeder junctions before using any stopping rule. Any new physics stays separate from the historical profiles.

### Does a better design score imply better physical consistency?

The [physical wire prototype](../../experiments/design/README.md) used the unchanged kernel to optimize three familiar antennas. The [first and selected changes](../../experiments/design/results.md) improved on all four comparison meshes per antenna. On every mesh the dipole and Yagi nonetheless radiated a slightly smaller fraction of their accepted power after optimization. For the selected 4× Yagi, changing only the subdivision of the voltage span reduced a 10.275% deficit to 0.00455% with almost unchanged directivity along +x. In the [free-space copy of the routed doublet](../../experiments/design/balance.md#free-space-copy-of-the-routed-doublet) that change reversed the sign of the error. Ground losses remain outside this check.

**Future controls.** Retain both drive representations, a known reference plane and the same physical comparison geometry. Check the port, full complex fields and conservation together. Track approximation switches even on fixed meshes. One [28.4 MHz interaction](../../experiments/design/switch.md) changed branch with a 0.121 mm guide displacement. Keep the original finite differences and its measured jump as controls for a future method.

### Does stable impedance close the power budget?

**Check both independently.** On the [routed free-space doublet](../../experiments/meshing/README.md#what-the-power-check-caught) with 98 segments, impedance varied at most 4.03% across four additional meshes. Gain in the chosen direction varied by 9.84%. At 28.4 MHz the far power exceeded the accepted power by 12.83%. Moving one adjacent boundary on each conductor can also change which end of the feeder appears more sensitive. Keep the measurement, frequency, placement and physical terminals with every comparison.

When revisiting the wire physics, repeat the independent boundary motions and signed energy checks before comparing the two formulations on these same layouts. Retain the original NEC-2 choices and numerical controls. Above real soil, include the power entering the ground before using conservation as a test.

### Segment length, feed width and resonance

**Documented restriction and local signal.** The [NEC-2 guide](https://www.nec2.org/part_3/secii.html) discusses segment length/radius and EK at bends. §§2.1–2.3, pp. 5–26 / 7–28, distinguish three effects.

- Repeat the 0.5λ dipole of radius 0.01λ and the 0.1λ square loop of the same radius, figs. 2.1.2–5. Keep the physical ends fixed. Record local current ripples at ends and near the source, |I| peaks, conditioning, R and X separately, and minimum Δ/a. Mark overlap at corners. Preserve failures at extreme Δ/a as stress tests.
- Repeat [the feed test](README.md#feed-and-radius-discontinuities), figs. 2.2.7–13. Compare one short source segment, three adjacent short segments and uniform subdivisions. Record accepted power and field integrals through the source region, figs. 2.2.1–6 and 14–19. The 0.475λ admittance study uses radius 10⁻⁶λ. The detailed near-field figures use a different radius. Preserve that distinction. For lossless controls start with a 0.1% power balance screen after confirming angular integration within 0.01%.
- Sweep electrical length through the first resonance and antiresonance at thickness factors 2 ln(L/a) of 20, 15, 10, 8 and 7, figs. 2.3.1–20. Pair center-segment and center-junction sources at the same location, with total voltage fixed. Separate fixed physical gap and one-element gap sequences. Compare peak conductance and its frequency, the susceptance zero and the impedance maximum. Halve the frequency step until shifts are below 0.1%. The manual credits NEC-4's sinusoidal basis with faster convergence in some cases, especially relevant to tuned parasitic elements.

### Separating quadrature from the wire mesh

The [offset parallel pair](../../experiments/solvers/radii.md#equal-radii-and-gradient-tracking) caught a quadrature error in the earlier Galerkin method. With two 14 m wires at 10 mm separation, 0.75 m axial offset, 1 mm radius and seven intervals each, raising the old receiving order from 12 to 256 moved reactance from −309.939 Ω to −318.202 Ω. The [analytical implementation](../../experiments/integration/paths.md) agrees with an independent weak integral on those cuts. A sweep of offsets also checks the derivative and the sign of the slope.

For future changes, isolate quadrature on a fixed mesh before varying the cuts. Preserve the physical drive extent. Check fresh and restarted solutions, forward and reverse derivatives, conductor loss where applicable and integrated radiation. The [architecture review](../../docs/solver-architecture-review.md#what-remains-open) records the measured differences. No independent physical reference has been established for this offset pair.

### Arithmetic precision and straight wires

**Historical numerical risk.** [Burke's 1998 note on NEC-2 precision](https://www.devilsfoot.com/Nec/Archive1998/0284.html) identifies cancellation in the near-axis field beyond a segment end. Small orientation errors on a nominally straight wire can compound the problem in single precision. Preserve the engine's actual floating-point profile and geometry rounding. Later, compare 21, 41, 81 and 161 segments on an isolated straight dipole and repeat under rigid translations and rotations. Keep the radius, physical length and electrical frequency fixed. Transform current and field coordinates back into a common frame and correct the far-field phase origin. A port impedance change under translation needs no independent antenna measurement to flag. Examine the recorded double-precision [loop translation control](README.md#driven-loop) separately. It establishes sensitivity without identifying the same mechanism.

### Small driven and parasitic loops

The [earlier Galerkin observations](../../experiments/solvers/validation/README.md#the-manual-probes) meet the criteria below on the original meshes from 0.02 through 0.001 wavelength at the sampled perimeters. At 0.0005 wavelength the 44- and 88-piece loops exceed the resistance limit. The [translation controls](../../experiments/solvers/validation/evidence/manual-controls.csv) supply R and X at the shifted origin.

**Direct historical concern.** [Burke's 1988 modeling guidelines](https://digital.library.unt.edu/ark%3A/67531/metadc1060994/m2/1/high_res_d/5088865.pdf#page=8) warn about electrically small loops in older NEC versions. §2.4, pp. 27–29 / 29–31, figs. 2.4.1–3, separates a driven loop's conditioning from a different mechanism in a coupled loop.

- For [the driven loop](README.md#driven-loop), find the smallest circumference/λ where X/u changes less than 5% from its 0.01 control, resistance is positive and agrees with the resolved small-loop limit within 5%, and complex current variation stays below 1%. Repeat at the translated origin. Require agreement of reactance to 0.1% before interpreting changes of a few percent. Report the **contiguous** stable interval on each mesh. A later passing sample after a breakdown does not extend it.
- For the coupled case use a dipole alongside a square loop with spacing/side 0.2. Document the chosen wire radii, orientation, exact source and near-side probe. Sweep frequency down at fixed geometry and record the complex current at that probe. A scalar-potential gradient integrates to zero around a closed loop. Check the closed-path residual separately from the physical circulation of the vector-potential term. Test for current that grows as frequency falls. Freeze additional geometry assumptions before scoring, since the figure alone underdetermines the actual mesh.

### Wire and surface junctions

The [mixed solver experiment](../../experiments/solvers/surfaces.md) found that a rule adequate at a wire center could miss most of the field close to a contact. Integrating the full contribution of the joined face on every wire test reduced the change under wire refinement. Both methods retain the historical magnetic patch tests. Compare with independent metal-surface calculations and measured admittances before drawing a conclusion about accuracy.

**First comparison.** Section 3.1, pp. 30–37 / 32–39, figs. 3.1.1–14. The [monopole on a conducting box](../../experiments/solvers/validation/README.md#monopole-on-a-conducting-box) compared the two earlier methods on the 10 cm cube with a 6 cm vertical monopole of radius 0.8 mm. It includes the centered wire and the 5.15 cm displacement toward a corner. Neither the measured admittance nor power balance is settled. The measurement used a 78 cm square ground plane. Burke's model and the comparison used an infinite one. Resolve this difference and the drive fixture independently.

1. Compare both complex admittance components at the [16 secondary observations](evidence/box.csv). The central susceptance is near zero at 1,140 MHz. The corner curve crosses zero between 1,180 and 1,200 MHz. Test sensitivity to a few MHz of frequency displacement and to transcription of the axes. Obtain primary [impedance](https://doi.org/10.1109/TAP.1987.1144172) and [pattern](https://doi.org/10.1109/8.60978) evidence before selecting quantitative acceptance limits.
2. Vary wire and patch sizes independently. In the legacy formulation compare 11 × 11 surfaces to a 21 × 21 top, over several wire segment counts. For connected edge meshes compare 10 × 10 and 20 × 20 surfaces with 8 and 16 wire segments, then cross the choices. Check current continuity, the shift of the admittance peak, input reactance and power. Refine the port separately. Equal wire and patch scales can mask sensitivity.
3. Compare both polarizations, azimuthal symmetry and weak cross-polarization on mirrored meshes. Record absolute field error when the reference is near zero. The manual uses different frequencies for current and pattern examples. Its fig. 3.1.14 caption and surrounding text disagree over placement. Keep that figure out of numerical acceptance until resolved.

§3.2, pp. 38–40 / 40–42, figs. 3.2.1–6, adds a consistency test. Use a half-loop 9 cm long and 2 cm high with radius 0.9 mm on the cube. The 1 GHz top drive and the 200 MHz base drive are separate cases. Repeat with 3 and 6 subdivisions per vertical leg and test both junctions. No measured half-loop comparison is supplied.

## Ground and modeling uncertainty

### Horizontal wires and propagation

**Ground implementation differences.** Preserve the [7.15 MHz study](../../research/ground.md) and the [independent reproduction](../ground_reference/README.md) using the author's November source, deck generator and result reader. Python matches all 42 displayed numbers. The reconstruction and later Fortran codes have positive reactance near 0.02λ. Python gives negative reactance there, including with the Sun-4 table. These results distinguish implementations and provide a regression target for each.

After compatibility, isolate the grid-selection rule around 0.2λ in INTRP and the complementary direction factors in GWAVE separately. Keep the deck, grid and arithmetic fixed for each comparison. Compare the resulting complex fields with an independent evaluation across the boundary before comparing complete impedance and zenith gain. Include 0.02, 0.05 and 0.50λ and all four remaining heights as controls. The existing direct integral shares wire assumptions. It cannot independently identify the historical answer or demonstrate measurement accuracy.

§4.1, pp. 41–43 / 43–45, figs. 4.1.1–4, gives three separate validation problems.

- Lower a 0.4λ horizontal wire of radius 10⁻⁸λ over εᵣ = 16 down to h/λ = 10⁻⁷ from 0.1. Pair the 15-segment center source with 16 segments with a source at the center junction. Track the R and X curves and their sign changes. Repeat on the strip model only as a distinct geometry.
- Check current decay and modal interference on the 40λ wire, radius 10⁻⁶λ, 1,600 segments, over complex relative permittivity 16 − j16. Keep the source and termination regions out of fits.
- For the 10λ, 400-segment case over εᵣ = 16, fit unwrapped phase and log magnitude to the matched current. Use independent interior fit windows and perturb the termination. Compare Re(α) and −Im(α) for exp(−jk₀αx) with [Chang and Olsen](https://doi.org/10.1029/RS010i008p00823). A fit dominated by standing waves or a second mode is inconclusive.

### Loops and buried radials

**Test transfer from later versions.** §4.2, pp. 43–46 / 45–48, figs. 4.2.1–4. The [analytic comparator audit](wait.md) checks the horizontal loop. Keep the uniform-current, quasi-static regime explicit. For the vertical loop, set thickness 2 ln(2πa/c) = 15 with loop radius a and wire radius c. Use εᵣ = 16, lower-edge clearance h/a from 0.1 to 10 and small ka. Track negative input resistance, its absolute magnitude and the effect of mesh and ground interpolation. The plotted negative values belong to NEC-4. Test the pinned NEC-2 separately.

**Outside the NEC-2 buried-wire capability.** §4.3, p. 47 / 49, fig. 4.3.1 and Appendix B, pp. 55–58 / 57–60. Distinguish a buried 32-wire screen from a surface approximation. Compare an upper-hemisphere integral normalized by 4π, including losses in the ground. Divide a hemispherical *mean* by two only when supplied as that mean. In the parameter sensitivity study compare 8, 16, 32 and 128 radials. Hold dimensions in free-space wavelengths and record ground conductivity, frequency and permittivity. Verify the ambiguous wavelength subscript on p. 55 before reproducing exact dimensions.

### Measurement uncertainty

Run the [NBS comparisons](README.md#independent-measurements) alongside any later numerical improvement. Preserve the signed residuals for all six arrays, beamwidths, and front-to-back ratios. A change smaller than the stated range accuracy needs additional evidence. Record antenna height, feed geometry, matching, conductor, boom, ground and illumination assumptions. A model tuned on these six Yagis needs a new independent measurement set.

### Saved systems and the discontinuity source

On the ordinary free-space wire, [point work and jump tests](../../experiments/solvers/discontinuity.md) check the integrated source independently of a saved system. Reversing an inclined wire with unequal neighboring lengths changed feed current by 21.8% under collocation and 0.66% in the earlier Galerkin study. Both use the length of the segment after the source. Compare against a symmetric drive of specified physical width or a resolved gap before changing that convention. The installed historical convention remains fixed.

**Observed restart dependence, December 2026.** The [synthetic dipole](../../tests/test_green_jobs.py) is a straight 0.5 m wire of radius 1 mm in free space at 299.8 MHz. Save its nine-segment system with `WG`, then use `GF`, plain `GE`, `EX 5 1 5 0 1` and `XQ`. Both pinned Fortran builds give 96.1942 + j50.6059 Ω when the reader follows the writer across `NX`. A fresh process reading the native file gives the same answer in the 1981 build and 0.00870511 + j0.00519489 Ω in NEC2DX.

Control the process history with an unrelated ordinary `EX 0` solve on that same geometry before `NX`, holding the imported file and reader deck fixed. At preceding `KH` values of 1, 0.2, 0.05 and 0.001, NEC2DX prints reader resistances of 96.1942, 96.1813, 81.3534 and 0.00870511 Ω. The 1981 reader prints 96.1942 Ω throughout. NEC2DX MAIN skips CMNGF for zero added unknowns. That routine normally assigns RKH and IEXK in /DATAJ/. The [restart tests](../../docs/ngf.md#restart-behavior) separately check this dependence in ordinary near fields.

Before supporting this source after `GF`, trace QDSRC, TBF and EFLD and compare their drive vectors with a direct rebuild. Include both file lifetimes, an extension, conductor loading and an ordinary voltage-source control. Keep the historical results separate from physical validation of a feed model.

### Duplicate conductors and zero-length lines

In the public xnec2c aircraft the same conductor appears twice in reverse. The [two historical basis paths](../../docs/wire-geometry.md#repeated-segments) treat this as a special case. In another model, copies of a Moxon occupy the same positions because both NEC-2 readers apply `GS` to all preceding geometry. The transmission lines infer zero length, and NEC2DX emits nonfinite currents. Preserve these inputs for compatibility diagnosis only.

For later physical validation, separate members by a controlled spacing and vary mesh density at each spacing. Track current balance, power, matrix conditioning and impedance as two wires approach. Compare a single conductor and a properly separated pair against an independent method with resolved conductor surfaces. For lines between coincident ports compare an explicit ideal voltage constraint with a sweep of short, finite electrical lengths. Keep both experiments outside the compatibility score.

### Sign of the input power on closely coupled wires

The [signed power controls](../../docs/signed-power.md) reproduce a cancellation in both historical solvers using two parallel 0.5 m dipoles with 1 mm radii and 3 mm between their axes. Use free space, 80 MHz, `EK` and opposite centre drives of ±1 V. With seven segments on each wire they report +1.9043 × 10⁻¹⁰ W of total input power. Changing the second wire to nine segments and moving its feed to the new centre gives −3.9961 × 10⁻⁸ W. Both report 100% efficiency. In the second [public assessment](../../docs/qualification.md#second-independent-assessment), two anapole designs also gave negative totals with both the historical and reconstructed numerical paths.

For later physical validation, keep equal and unequal segmentation as separate controls. Vary spacing in wire radii, mesh density and feed phase. Compare the signed sum of the port powers with an independently integrated far-field power using the **complex fields** before conversion to dB. Record the current imbalance, matrix condition, centre-to-centre distance and length-to-radius ratio at each step. Check the Hermitian part of the multiport impedance on a passive control and compare against a conductor-surface calculation where available. Retain the original gain floor and sign in the compatibility path.
