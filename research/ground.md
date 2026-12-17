# What we learned from dipoles over ground

**A ground selection changes the physics and the numerics.** Preserve the requested method in the interpreter. Expose a separately selectable, converged integration path as a reference during development. The economical approximation can produce nonphysical results and the more expensive historical method has its own discontinuities. The [NEC-2 modeling guidance](https://nec2.org/part_3/secii.html) describes restrictions on the near-ground approximation. The deliberately low cases below probe its limits.

## A test anyone can repeat

Use a 0.5 m straight wire of radius 1 mm, divided into 31 segments, with a center voltage source at 299.792458 MHz. Rotate the wire from horizontal through 45° to vertical. Hold the **lowest tip** at one of nine clearances from 5 mm to 2 m. Real ground has relative permittivity 13 and conductivity 0.005 S/m. Compare the same physical geometry at each setting. [All 81 reference runs](../benchmarks/results/heights.csv) include a perfect-conductor control. For the reflection coefficient and perfect conductor cases the tensor solver matched input impedance to within 5e−10 relative on these 54 runs.

| Horizontal clearance | Reflection approximation R | PyNEC Sommerfeld–Norton R | Direct spectral R | Spectral X |
| --- | --- | --- | --- | --- |
| 5 mm | −16.16 | 183.32 | 183.54 | 175.25 |
| 10 mm | 1,248.21 | 143.38 | 143.35 | 117.88 |
| 25 mm | 79.02 | 103.13 | 103.20 | 65.21 |
| 100 mm | 56.51 | 64.58 | 64.53 | 57.79 |
| 250 mm | 96.63 | 95.64 | 95.64 | 65.24 |
| 500 mm | 81.01 | 80.06 | 81.11 | 37.66 |
| 2 m | 84.71 | 84.64 | 84.71 | 45.38 |

All impedances are in ohms. The 5 mm negative resistance on a passive, single-source problem also produces a gain table at the reference floor. A production API should surface a diagnostic with the complex port value and the method that produced it. A backend must never silently upgrade a requested method and present the answer under the old label.

![Relative feed impedance error on a logarithmic scale compared with direct spectral integration at three angles and nine heights](figures/ground.svg)

The two panels use identical scales. At 10 mm the simple horizontal model differs from the spectral port value by about 1,488%. The largest discrepancy for GN 2 in these cases is about 1.19%, on the horizontal wire at 0.5 m. The direct integral is a numerical comparison, with its own limitations below.

## Reconstructing a published 40 m band sweep

Mike Markowski’s [horizontal dipole sweep](https://udel.edu/~mm/nec5/dipoleHgtSweep.html) gives seven heights with feed impedance and **zenith** gain, using a 20 m horizontal wire, 1 mm radius, 21 segments, 7.15 MHz, relative permittivity 13 and conductivity 0.005 S/m. These cases use a different mesh from the 4 m high, 41-segment wire in the core suite. We compared with the column labeled NEC-81. The NEC-5 case uses another basis and feed definition. The published values are simulation results. The exact reference build, ground table and original run artifacts were unavailable.

[Reconstructed decks](../benchmarks/heights/free/) use heights in wavelengths, with λ computed from the reference numerical convention. [The experiment](../experiments/reference/height_sweep.py) separately repeats every case using heights rounded to 0.1 m. At 0.02λ this changes the simple-model impedance by 19.48 Ω. Across the 21-segment cases, the following are absolute differences in the complex impedance, in Ω. [Data and the 41- and 81-segment controls](../benchmarks/results/height_sweep.csv)

| Height in λ | GN 0, PyNEC vs published | GN 2, PyNEC vs published | GN 2, PyNEC vs spectral |
| --- | --- | --- | --- |
| 0.02 | 0.058 | 19.694 | 0.074 |
| 0.05 | 0.027 | 2.338 | 0.018 |
| 0.10 | 0.061 | 0.008 | 0.031 |
| 0.15 | 0.067 | 0.049 | 0.008 |
| 0.25 | 0.062 | 0.043 | 0.0005 |
| 0.35 | 0.048 | 0.032 | 0.0002 |
| 0.50 | 0.063 | 6.916 | 0.805 |

The largest GN 0 zenith-gain difference from the published values was 0.0046 dB. For GN 2 it reached 0.438 dB at 0.50λ. At the lowest height the GN 2 feed was 77.54 + j9.81 Ω in PyNEC and 77.62 + j9.80 Ω in the direct integration. The published reactance has the opposite sign. Changing the mesh to 81 segments leaves both local values near +10.27 Ω. Rounding the height changes the local GN 2 impedance by 2.69 Ω, far below the observed discrepancy. The direct integration and the local legacy implementation share several conventions. Their agreement cannot establish which reference should define a new profile. Retain these as disputed cases for an independent run with pinned inputs and ground tables.

## An independent check of the reflected term

The [spectral calculation](../experiments/tensor/halfspace.py) shares the wire basis, direct free-space operator, normalization and source with the tensor solver. It derives the reflected interaction by integrating plane waves at a flat, nonmagnetic half-space. It uses no NEC ground grids, fitted images or PyNEC calls. The relevant derivation is the half-space dyadic and Bessel reduction in [Cho and Cai](https://arxiv.org/abs/1610.04479). This implementation uses the positive-time sign convention and specializes to parallel testing and source tangents. [Michalski and Mosig](https://doi.org/10.1080/09205071.2015.1129915) give the broader context for Sommerfeld integration.

In wavelength units write `k = 2π`, `q = k_horizontal/k`, `w = sqrt(1−q²)` and `v = sqrt(ε−q²)`. Choose the outgoing branch with nonpositive imaginary part. The complex relative permittivity uses `ε = εr − i η σ λ / k`. Set `rs = (w−v)/(w+v)` and `rp = (εw−v)/(εw+v)`. For a common tangent (ux,0,uz), azimuth α of the horizontal separation, and J₀ and J₂ evaluated at k q times that separation, the angularly integrated projection is

```text
ux² [ (rs − w² rp) J₀ + (rs + w² rp) cos(2α) J₂ ] / 2
  + uz² q² rp J₀.
```

The mixed xz and zx terms cancel for equal directions. A different direction at each end requires the complete dyadic. Multiply this projection by `exp(−i k w H)` with H the sum of source and test heights, integrate with Weyl measure `−i k q dq/w`, and apply the field normalization. Testing includes a one-radius transverse displacement. Integrate along the source with the constant, sine and cosine weights. Finally contract with the sparse basis columns, add the direct operator and solve. The direct term uses the historical integration rule with KH disabled.

The propagating spectrum becomes a finite integral in w from 0 to 1. Substituting `w = −i t` makes the evanescent part exponentially decaying with measure `i dt` before the common prefactor. The real-axis panels cluster near the second medium's transition for this soil. They resolve the largest Bessel argument in each group of comparable heights. This is a slow diagnostic and is intentionally limited to the studied soil. It needs new error controls for other media, grazing poles, layered ground, touching wires and near-zero losses.

### Checks that could falsify the implementation

1. Set rs = −1 and rp = 1. The result must reproduce the analytic perfect image including its orientation. Across the 27 comparisons the largest relative Frobenius difference in the reflected matrix was 9.19e−10. The small rod array also has a direct image test.
2. Change the source rule from 12 to 20 points, spectral panel order from 20 to 32, and the exponential truncation argument from 44 to 55. The largest relative change was 4.24e−9 for the reflected matrix and 1.13e−7 for input impedance. These are refinement differences. No rigorous error bound or physical measurement follows.
3. Compare the full complex input impedance with the historical ground solution. On the [27 points](../benchmarks/results/spectral.csv) the largest difference was 1.064 Ω, or 1.19% relative to the refined result, for the horizontal wire 0.5 m high. Increasing KH to 999 wavelengths reduced this discrepancy by less than 0.001 Ω. There is another approximation in play.
4. Hold the PyNEC coefficients fixed, recover the three component currents, and evaluate the pattern with the tensor far-field operator for a homogeneous reflecting plane. On [four single wires](../benchmarks/results/ground_fields.csv) and [the reflector](../benchmarks/results/ground_array.csv), both complex field components together agreed to within 2.24e−11 relative. Replacing those coefficients with the spectral solution moves the patterns. This separates far-field evaluation from the current solution.

## A second discontinuity

The [NEC2++ field code](https://github.com/tmolteno/necpp/blob/master/src/nec_context.cpp) switches the ground correction between a segment integral with interpolation and a Norton point-element expression at a **squared** separation of 0.95 wavelength². In the horizontal case the central image separation is twice the wire height. The predicted transition was at `h = λ sqrt(0.95)/2 = 0.4873448861 m`.

| Change in height from h−10 nm to h+10 nm | Absolute change in impedance | Central slope of R |
| --- | --- | --- |
| PyNEC GN 2 | 0.0440800 Ω | −2,186,861 Ω/m |
| PyNEC GN 2 with KH = 999 | 0.0440800 Ω | −2,186,858 Ω/m |
| Direct spectral | 0.00000288 Ω | −134.7 Ω/m |

The [step study](../benchmarks/results/ground_boundary.csv) includes controls 1 cm to either side and four difference steps. The finite jump persists as the step shrinks. This is a numerical boundary. It is separate from the [ordinary KH cutoff](gradients.md). Recording only a success status from the linear solver would miss it.

## Larger test and reuse

The [parallel-rod implementation](../experiments/tensor/ground_array.py) groups the 1,066-segment case by source and observer lengths, lateral displacements and sums of heights. Uniform horizontal rods in this generator admit 100 distinct wire-pair blocks and 21,500 signed displacement samples before source quadrature, in place of 1,136,356 segment pairs. This reuse is specific to the regular geometry. Reversing which wire is the source can change the block.

For [reflector_soil](../benchmarks/models/reflector_soil.nec) the refined spectral port was 69.8140 + j57.8331 Ω. The reference was 69.7763 + j57.8490 Ω. The port difference is 0.0452%, the relative current difference 0.295% and the relative complex field difference 0.590%. Doubling the source order from 6 to 12, increasing the spectral order and extending the tail moved the currents by less than 2e−14 relative on this geometry.

| Reference directions included | Largest absolute gain difference |
| --- | --- |
| Within 10 dB of peak | 0.031 dB |
| Within 20 dB | 0.141 dB |
| Within 30 dB | 0.452 dB |
| Within 60 dB | 1.408 dB |

Peak gain itself changed by only 0.0075 dB. The largest sampled discrepancy occurs at θ = 75°, φ = 228°, 47.06 dB below the reference peak. Retain the complex field error and a table by depth below peak. A single maximum or the peak alone gives an incomplete picture.

## Engineering implication

There is a numerical path to useful finite ground. **Exact compatibility with GN 2 is still open.** The five GN 2 cases have exploratory spectral comparisons outside the 59-case compatibility tally. They require separate implementation of historical tables, interpolation, asymptotic switching and tolerances. Use the spectral path to qualify a future smooth model against independent published half-space values. Test material and frequency scaling, heights near each transition, mixed orientations and ground-contact rules before generalizing.
