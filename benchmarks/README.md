# Wire antenna benchmark decks

The opening `CM` cards in each model based on a published design give the
source and a link. Both formats carry the same credit. The hashes in
`inventory.csv` cover the complete files, including these comments.

This is a set of 64 single-frequency problems in two serializations. Every case can be described without a proprietary model. There are four reconstructions of published NEC examples, 20 variations of two W4RNL examples and 40 generic cases. These cases share geometry and numerical assumptions within families. Count families when assessing how much independent evidence you have.

## Run a small selection first

Start in `models/` for free-field input or `fixed/` for fixed-column input. Select the format your engine supports. The files represent the same problems at slightly different coordinate precision. A reader that only tokenizes on spaces will misread some fixed-column records. All floating-point entries have explicit decimal points, including the RP steps, to avoid implied decimals in some Fortran builds. The free-field C++ geometry reader in the pinned PyNEC library accepted all of the free geometry records tested. It interpreted some fixed records incorrectly without an error. Use the format your program expects.

| Model | Why include it | Feed impedance in Ω | Peak in dBi |
| --- | --- | --- | --- |
| [half](models/half.nec) | Center-fed, 0.5 m long, 1 mm radius, 21 equal segments, free space | 84.820 + j48.022 | 2.178 |
| [monopole](models/monopole.nec) | 0.25 m vertical, bonded to a perfect ground plane | 42.077 + j24.481 | 5.189 |
| [inverted_v](models/inverted_v.nec) | Two sloping wires above a perfect ground plane at 3.8 MHz | 13.565 − j229.260 | 7.592 |
| [horizontal_g1](models/horizontal_g1.nec) | 20 m wire 4 m high at 7.15 MHz, perfect ground | 18.725 − j12.738 | 8.826 |
| [horizontal_g0](models/horizontal_g0.nec) | Same geometry, reflection-coefficient approximation | 41.964 − j12.724 | 4.979 |
| [horizontal_g2](models/horizontal_g2.nec) | Same geometry, Sommerfeld–Norton ground | 49.773 − j15.480 | 4.221 |
| [phased](models/phased.nec) | Two driven dipoles, 90° relative voltage phase | 4.431 + j204.998 and 60.054 + j42.337 | 5.217 |

Values above use the free-field files and PyNEC 2.4.1. A half-wavelength cut length is not the resonant length. The test retains the resulting reactance. All figures are numerical outputs for these discretizations. They are unsuitable as physical calibration data.

## Files and how to compare

- [inventory.csv](inventory.csv) has one row per model and SHA-256 checksums of both inputs. `gn` is −1 for free space, 0 for reflection coefficients, 1 for perfect ground and 2 for Sommerfeld–Norton. `ek` indicates the extended kernel. `tensor` and `snapshot` record which cases have a tensor comparison and an archived matrix in the accompanying research workspace. The standalone deck pack omits matrices and code.
- [checks.csv](checks.csv) has one row per excitation per serialization, 132 rows altogether. Each file was read by the study's subset parser and evaluated via the uninstrumented PyNEC API. No original Fortran parser was used. The reference uses its own physical constants. Some engines need separate ground data or a larger segment limit.
- Join rows by `name,style,tag,segment`. `local` is the one-based segment within the tag, `segment` is the one-based absolute number. The two-source cases are `phased` and `crossed`. V and I are peak complex phasors in volts and amperes. R and X give the active port impedance V/I. `P_W` is the port contribution to input power, Re(V I*)/2. Sum it across sources.
- Pattern values repeat across sources. The reported maximum uses θ from +z, in steps of 3° to 180° in free space and 90° over ground, and φ from +x toward +y at 0°, 6°, …, 354°. Symmetries and pole degeneracies can give many equivalent maxima, so the sample angle is descriptive. `sky_fraction` integrates linear power gain over the sampled domain divided by 4π, with trapezoidal weighting in θ including sin θ. It can expose inconsistent power balance. A value below one is expected with losses.
- For initial triage use relative complex impedance error |Z−Zref|/|Zref| and absolute peak error in dB. Flag discrepancies over 0.1% and 0.05 dB for review. These are suggested screening levels for other programs with different constants and printing precision. Check raw currents, power and complete patterns for a solver qualification.

## A historical job with successive executions

The supplemental [guide example 1](guide/example1_free.nec) and [fixed version](guide/example1_fixed.nec) preserve the execution sequence of the [published command list](https://nec2.org/part_3/examples/ex1.html). They combine the two physical example 1 cases in a single job. They are additional files outside the 64-case inventory. The source on absolute segment 4 stays active after XQ. A series load, PQ and NE request a new solution with charge and 15 near-field samples on a line one radius from the wire axis. The ordinary single-job parser for the generation suite does not accept this sequence. It has its own trace interpreter.

In the archive, `guide/checks.csv` gives 13 selected [published numerical anchors](https://nec2.org/part_3/examples/ex1.out) for each serialization. In the research tree the same table is `results/guide.csv`. `feed` is in ohms, `first_current` in amperes, `first_charge` in C/m and field components in V/m. The sampled points are numbered 1, 8 and 15 for feed, mid and tip. The study uses the historical default frequency 299.8 MHz. A diagnostic column holds the older wavelength constant by changing the numerical frequency of the calculation.

## Voltage and gain of a 20 m dipole at seven heights

The [free](heights/free/) and [fixed](heights/fixed/) height sets are a separate reconstruction of [Mike Markowski’s 40 m band height sweep](https://udel.edu/~mm/nec5/dipoleHgtSweep.html). Each `hf_NN_gG` uses a 20 m wire along x at 7.15 MHz, 1 mm radius, 21 segments, center feed and ground G. NN is height in hundredths of a wavelength. Compare the impedance and **zenith** total gain, θ = 0°, φ = 0°. The core `horizontal_g*` cases use 41 segments and 4 m above ground. They serve a different test.

The archive’s `heights/checks.csv` gives local results in Ω and dBi. It is `results/height_sweep.csv` in the research tree. Use rows with `n = 21` for the decks. Heights are based on 299795637.69272923 m/s. The table uses full precision and the fixed files round coordinates. `pynec_*` are stock API results. `study_*` use NumPy with simple reflection for GN 0 and a direct spectral integral for GN 2. `external_delta_*` compare local PyNEC with the published NEC-81 column. This is a comparison with published simulations. The GN 2 discrepancies at 0.02, 0.05 and 0.50 wavelengths are unresolved. The additional 41- and 81-segment rows test sensitivity. The optional checker for the core inventory omits this supplement.

## Network supplement

The [free](networks/free/) and [fixed](networks/fixed/) folders in `networks` contain six additional cases. These are separate from the 64 single-frequency cases in the root inventory. Each has one source, a contiguous network group, and a standard pattern request. They use [TL](https://www.nec2.org/part_3/cards/tl.html) or [NT](https://nec2.org/part_3/cards/nt.html). The optional checker for the main inventory does not cover this supplement.

- [manual5](networks/free/manual5.nec) reconstructs the antenna and lines from [NEC-2 User’s Guide example 5](https://www.nec2.org/part_3/examples/ex5.html). It uses the common study RP grid, a unit source and explicit counts and defaults. The published impedance is 42.3249 − j0.448542 Ω. The 12 center terminals are connected by 11 crossed lines. The far end has a 0.02 S shunt.
- [direct](networks/free/direct.nec) and [crossed](networks/free/crossed.nec) hold two dipoles fixed and reverse a single transmission line. [shunts](networks/free/shunts.nec) specifies the length and terminal admittances. [admittance](networks/free/admittance.nec) and [above_soil](networks/free/above_soil.nec) apply the same reciprocal two-port to a pair in free space and a pair above finite ground.
- In the archive, `networks/checks.csv` contains one check per case and format. In the workspace the table is `results/networks.csv`. PyNEC gives `ref_R` and `ref_X` in Ω, `input_W` and `peak_dBi`. The remaining solver columns use the study’s terminal calculation. `drive_I_A` is the source current magnitude. `wire_I_A` is the physical wire current magnitude on that segment. Using the latter to compute source impedance gives a wrong result when a network also draws current.

## Provenance and scope

All input files were generated from dimensions and parameters. No upstream program, original listing, report text or user study is included in the deck pack.

- `manual1_*` and `manual3_g*` reconstruct [NEC-2 User's Guide](https://nec2.org/part_3/toc.html) examples 1 and 3 as separate runs at explicit frequencies. These exercise a series load and a thick vertical wire with the extended kernel. Tags, execution order and observation grids are standardized. See the [original example 1 output](https://nec2.org/part_3/examples/ex1.out).
- `cebik_*` uses L. B. Cebik, W4RNL, [“Appreciating EK”](https://antenna2.github.io/cebik/content/amod/amod81.html). The dipole is 0.4836 m overall, divided into nine equal segments. The square has 0.2648 m sides and 11 segments per side. Each has several radii at 300 MHz with and without EK. The numerical suffix indexes radius in increasing order. These sweeps deliberately include thick-wire stress cases.
- The other cases are generated examples, including dipole lengths, offset feeds, loading, bends, split wires, a multiway junction, short and full loops, a folded dipole, a Yagi, closely spaced conductors, a fan, tilt angles above ground and a parallel-rod reflector. `sloped_*` angles are degrees above horizontal. Default real ground uses relative permittivity 13 and conductivity 0.005 S/m. Example 3 uses 6 and 0.001 S/m.
- `fan_5` deliberately stresses a shallow junction and yields a power integral near 1.56 in a nominally lossless configuration. Agreement on this case only shows that two codes share the behavior. The two largest problems, `reflector_free` and `reflector_soil`, use 1,066 segments each. They are intended for scaling tests.
- The 64-case deck format uses `CM CE GW GE EK LD GN FR EX RP EN` as needed, no extensions or UI metadata. Dimensions are metres, frequency is MHz. File names are only identifiers. There is no promise of coverage of all legal NEC input syntax.

The numerical reference for this edition is [PyNEC](https://github.com/tmolteno/python-necpp) 2.4.1 on Linux x86-64. The module SHA-256 was `87ee3895a4cc0c86165d0d9ee6d8363bbb0e4e7b44f5ddb4ac3dd5fb42db5496`. Please preserve the provenance when comparing or circulating these cases.
