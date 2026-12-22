# Physics validation after NEC-2 compatibility

**Keep the historical answer reproducible even when it violates a physical check.** These are the original Fortran measurements and controls. The [current solver comparison](../../docs/galerkin.md) explains how we chose the default solver. Compatibility mode preserves the historical results. Its [99% objective](../../ROADMAP.md#how-to-measure-99) concerns agreement with NEC-2.

[The research log](log.md) lists open questions, negative controls and tests that could settle them. [Version history](history.md) explains which differences to expect between NEC-2, 3, 4 and 5. [The loop reference audit](wait.md) checks a discrepancy in the manual against the original paper.

Our main source is G. J. Burke, *NEC-5 Validation Manual*, LLNL-SM-791163, September 24, 2019, the supplied 60-page PDF. Printed page 1 is PDF page 3. SHA-256 of the local edition is `5b4b63925fbc17c1d4314e9f5775a6b42cc0a5452f378b114e6887ad676710a0`. The PDF remains outside this repository.

## Installed solver comparison

The [Antsolve study](../../experiments/solvers/default/README.md#radius-steps-and-small-loops) reuses the 235 programs. It also checks the [conducting box](../../experiments/solvers/default/README.md#wire-on-a-box) and [open lines](../../experiments/solvers/default/README.md#closely-spaced-line). Tight two-wire spacing and wire contacts with surfaces still need independent checks.

The [earlier analytical Galerkin study](../../experiments/solvers/validation/README.md) uses the same 235 input programs and 33 translated loops as the Fortran capture. It also evaluates the [monopole on a conducting box](../../experiments/solvers/validation/README.md#monopole-on-a-conducting-box) at all 16 digitized measurement points. The original scorecards below remain unchanged.

The [six Yagis](nbs.md) compare both installed methods against the existing NBS range data. Run `make test-measurements` for the measurement checks and the numerical replay. The results below describe the earlier historical study.

## What was tested

We ran **235 public probes on each of two engines** plus **33 translation controls** on the Fortran engine. The probes cover four families of published examples and our controlled variations. They include intentionally difficult cases. The same test can support two distinct conclusions. Both engines can reproduce an anomaly, and a separate physical check can expose it.

| Test | NEC-2 Fortran | PyNEC | Independent check |
| --- | --- | --- | --- |
| Two-wire line, 144 cases per engine | 106.03 Ω and 359.39 Ω | 106.03 Ω and 359.38 Ω | For spacings of 1.1 and 10 diameters, ideal line impedances are 53.23 Ω and 359.19 Ω. Both engines retain the large close-spacing error under refinement. |
| PEC dipole, 42 cases | 0.99997, 1.20665, 1.06754 | 0.99998, 1.20665, 1.06757 | Integrated power gain should equal one. Here each arm has 50 outer segments. Compare uniform spacing, one tenfold shorter feed segment, then three adjacent short segments. |
| Small loop, 33 cases | 4 negative R, 6 nonpositive X | 5 negative R, 7 nonpositive X | The driven PEC loop in the small magnetic dipole limit should have positive resistance and inductive reactance. The failing rows depend on numerical details. |
| Stepped dipoles, 16 cases | 1.78157 and 1.80711 | 1.78141 and 1.80736 | Integrated power gain for the high-taper aluminum element, with the ordinary kernel and EK. A passive antenna cannot radiate more than the accepted power. |

**Why independent checks matter.** The high-taper case reports 99.68% efficiency in the Fortran power budget but 178.16% of accepted power when integrated from the printed far field. The budget subtracts computed losses from input power. It does not integrate the field. See the [recorded build](evidence/nec2d.json), generated `nec2d.f` lines 825–827 and 7226–7229. Changing a legacy answer to resolve this inconsistency would break the historical comparison.

The [Fortran table](evidence/nec2d.csv) uses the double-precision free-field `nec2d` lineage. The [PyNEC table](evidence/pynec.csv) uses the [recorded 2.4.1 build](evidence/run.json). Three runs per engine on the same host yielded byte-identical tables within that engine. We did not run NEC-3, 4 or 5. None of the counts here measure conformance coverage. Finite length, modeling assumptions, feed choices and precision all matter when diagnosing root causes.

## Run the checks

Run from the project root. These commands need only Python 3.10 or newer.

```sh
python3 -B -m unittest tests.test_physics_validation
python3 -B -m compatibility.validation.score --nbs benchmarks/nbs/nbs.csv
python3 -B -m compatibility.validation.score compatibility/validation/evidence/nec2d.csv
```

Add `--json` to see the per-case diagnostics. A successful exit means that the data was readable and complete and the diagnostics ran. Deliberate trouble cases remain visible. Tests of the archived observations apply only to the frozen dataset.

For live checks use the [study environments](../../research/reproduce.md). A single Python environment with the relevant dependencies can replace both paths. The capture command needs NumPy and PyNEC and requires a new output directory.

```sh
.venv-scipy/bin/python -B -m unittest tests.test_physics_validation_science
.venv-scipy/bin/python -B -m compatibility.validation.wait_check
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  .venv/bin/python -B -m compatibility.validation.capture .build/validation-new
python3 -B -m compatibility.validation.score .build/validation-new/pynec.csv --json
```

For a native replay, use the trusted build from `compatibility/fortran` and point `BUILD` to its directory containing `build.json` and `nec2d`. The [Fortran adapter](native.py) needs NumPy 2 or later. It creates the 235 inputs and the 33 translated controls, retains every listing in its own directory and checks source locations, currents, frequencies and requested pattern grids. Each deck uses nine significant digits at most for real fields before translation. Coordinate residuals below 10⁻¹⁵ m on loop axes become zero. [Provenance](evidence/nec2d.json) includes hashes over concatenated decks in protocol order, build identifiers, printed efficiencies and translated impedances.

```sh
.venv/bin/python -B -m compatibility.validation.native "$BUILD" .build/validation-native
python3 -B -m compatibility.validation.score .build/validation-native/nec2d.csv --json
```

[Capture](capture.py) constructs the physical models from [the protocol](protocol.py) and uses the existing public PyNEC API. [The scorer](score.py) accepts another engine's table with the archived header. Preserve one row per case, the requested frequency in MHz, segment count, signed complex port impedances in Ω, and applicable outputs. Blank columns denote inapplicable quantities. Missing, repeated, nonfinite and mislabeled cases fail data validation. Keep the input files, engine identity, run options and any failed requests alongside a new table. Report unsupported cases separately. A rounded report heading cannot replace a precise frequency in the input manifest.

For a separate **doublet with a physical feeder**, see the [power balance experiment](log.md#ladder-line-on-a-doublet) and [runnable deck](evidence/doublet.nec). These controls are outside the 235-probe archive and the compatibility score.

The [local power and mesh study](mesh/README.md) asks whether a physical discrepancy identifies the right wire spans to subdivide. It combines an independent derivation, signed Poynting flux, two electric-field components on the metal, measured changes after 1,065 equal-budget trials, and a second-frequency test on the same five antennas.

### Open two-wire line

Burke §2.1, pp. 7–10, PDF 9–12, figs. 2.1.6–7. Two parallel PEC wires in free space run from z = −5 to +5 m. Diameter is 2 mm. Drive the centers with +1 and −1 V in the same wire orientation. There is no bridging wire. Nominal frequency is 299.8 MHz. Vary spacing between axes from 1.1 to 10 diameters. Use 101, 201 and 401 segments per wire with and without EK. The wire meshes, step sizes and selected spacings are our controls.

1. Read both **active** impedances Zᵢ = Vᵢ/Iᵢ. By symmetry each 5 m half sees a 1 V differential excitation. Compute Y = (1/Z₁ + 1/Z₂)/2 and check the relative difference of the two admittances for common mode.
2. Sample at relative frequency offsets ±1,000, ±500 and ±250 parts per million. An ideal open line has Y = j tan(2πfℓ/c)/Z₀. At ℓ = 5λ, estimate Z₀ = 10π divided by the slope of Im(Y) with respect to f/f₀. Compare to (η₀/π) acosh(spacing/diameter) for the ideal transverse electromagnetic mode.
3. We used η₀ ≈ 120π Ω for this limit. Using the study engine's constants instead would change the reference by about 0.07%. The nominal 1 m wavelength differs from PyNEC's by about 15 parts per million. Keep those conventions fixed. The largest relative change from 500 to 250 parts per million was below 0.0063% on PyNEC and 0.0105% on the printed Fortran data. From 201 to 401 segments the largest change was 0.52% or less. A nominal 0.05% error at wide spacing is therefore below our resolution for a physical comparison.

### Feed and radius discontinuities

Burke §2.2, pp. 11–19, PDF 13–21, especially figs. 2.2.7–13. The free-space PEC dipole is 0.475 m long, with 1 µm radius and nominal 1 m wavelength. Each arm has 25, 50 or 100 equal outer segments. Divide the remaining center into one or three equal segments and place 1 V on the middle segment. With n outer segments per side, m middle segments and length ratio r, outer length is 0.475/(2n + mr) m and each middle length is r times that. Cases with r = 1 supply the control. Changing r changes the effective gap.

For the second probe, [W4RNL note 82](https://antenna2.github.io/cebik/content/amod/amod82.html) supplies two stepped aluminum dipoles at 14.175 MHz. The table in `protocol.py` describes each from center to one tip. Mirror it, convert inches to metres and use half the diameter for radius. Control variants triple each segment count, toggle EK, or replace the 25 MS/m conductor with PEC. The low-taper source is represented by an applied voltage at the same single port. The original publication mixes programs and source conventions. Its uncorrected high-taper value of 45.33 + j2.51 Ω differs from our 42.10 + j5.09 Ω in PyNEC and 42.10 + j5.08 Ω in Fortran. The low-taper entry of 76.49 + j19.23 Ω also differs from our Fortran 77.25 + j23.62 Ω. Keep those discrepancies open. No corrective geometry is applied.

For both tests integrate **power gain** relative to accepted power, in linear units. Axial symmetry gives one half of the integral of gain times sin(angle from wire axis) over 0 to π. Evaluate the polar cut of the z-directed wire and the azimuth cut at θ = 90° of the x-directed wire. Subsample the 0.5° cut at 1° and 2°. The largest absolute change from 2° to 0.5° was below 2.3 × 10⁻⁸ in PyNEC and 0.00036 in the Fortran listing. Its gain rounds to 0.01 dB, corresponding to a possible relative rounding error of about 0.12%. The full-sphere ratio should be one for a lossless model and at most one for passive conductors. Directivity, a normalized plot and mismatch-adjusted gain have different denominators.

### Driven loop

Burke §2.4, pp. 27–29, PDF 29–31, fig. 2.4.1. Approximate a circle by a regular polygon of fixed 1 m perimeter. Wire radius is 0.159 mm. Drive one segment with 1 V. Hold shape fixed during a frequency sweep and repeat at 22, 44 and 88 sides. Here electrical circumference u is perimeter/λ. The independent leading resistance for nearly uniform current is 320π⁴(A/λ²)² Ω, with A/λ² = u²/(4n tan(π/n)). This reduces to the circular expression on p. 44 in the many-sided limit. Compare the area of the actual polygon. Also measure X/u, which should approach a positive constant, and the largest deviation of each complex current divided by feed current from unity.

Only show fractional resistance errors for u ≤ 0.02 and a leading term above the greater of 10⁻¹⁴ Ω and 100 machine epsilons times |Z|. The floor is a reporting choice. It cannot establish the accuracy of a near-singular solve. Keep absolute errors, signs and reactance trends at all scales. Small perturbations can change signs in this regime.

**Translation control.** In free space the port impedance must be invariant under a rigid translation. In all 33 loop decks add exactly 1 m to both x endpoints of every wire in decimal arithmetic. Preserve all other tokens. With 88 sides the printed Fortran reactance at u = 0.01 changed by just 0.0042%. At u = 0.001 it moved from 3.32738 to 4.36060 Ω. At u = 0.0002 it changed sign, from −306.470 to +111.038 Ω. See `translated_loop_R_X_ohm` in the [control record](evidence/nec2d.json). The same decimal geometry can acquire different roundoff after translation. This isolates a numerical sensitivity without claiming a single source of the error. A zero deviation in the five-significant-digit printed currents means no *resolved* variation.

### Independent measurements

**NBS Yagis.** The optional `--nbs` input follows the [existing range-study table](../../benchmarks/nbs/README.md) and uses its six nominal cases. The scorer independently subtracts the reference dipole's gain and reads expected measurements from the frozen table. [NBS Technical Note 688](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf), §2, Table 1 and §3.6, reports a matched comparison at 400 MHz with estimated gain repeatability 0.2 dB and accuracy 0.5 dB. The archived mean absolute gain difference is 0.266 dB, while the three-element H-plane beamwidth is 16.06° wider. Record the mismatch in range environment before attributing these differences to a solver.

**Monopole on a cube.** [Sixteen secondary admittance points](evidence/box.csv) come from Burke figs. 3.1.3–4, printed p. 33, PDF 35. The red measured curves were already read from [Bhattacharya, Long and Wilton](https://doi.org/10.1109/TAP.1987.1144172) by Burke. We calibrated four axes separately and sampled existing vertices at eight common frequencies in each placement. Values are rounded to 0.1 mS. The original instrument uncertainty and first transcription error remain unknown. Use the observed sign changes as approximate frequency brackets, pending primary data. See [the junction plan](log.md#wire-and-surface-junctions) for the finite ground plane difference.

For an optional recalculation with Poppler 24.02.0, point `PDF` to the exact edition of the manual, then run the following command. The [extraction script](box_points.py) checks the hash before using the page coordinates.

```sh
python3 -B -m compatibility.validation.box_points "$PDF" | cmp - compatibility/validation/evidence/box.csv
```

Add `--box PATH` to the scoring command for a future table with columns `position,frequency_mhz,R_ohm,X_ohm`. Supply all 16 keys from the measurement table. The scorer computes 1000/Z in mS and reports signed component differences. No local cube solution is claimed.
