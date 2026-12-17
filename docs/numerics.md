# Wire solver conventions and validation

The [wire kernels](../necneo/kernels) use float64 geometry, complex128 interactions and the ordinary dense PyTorch solve. The model, matrix, voltage drive, currents and field projections are independent of the parser and report writer. Neither a native executable nor a research package is needed at runtime.

## Units and order

- `Plan(model)` takes a single-frequency model with metre coordinates, metre radii, a frequency in MHz and one-based tag-relative source locations. Its `feeds` are zero-based global indices. A tag of zero selects an absolute segment.
- `geometry()` returns normalized segment centers, lengths and radii, direction cosines and wavelength in metres. Its optional `frequency` argument takes Hz. Tensor overrides to `starts`, `ends` and `radii` preserve autograd for fixed connections and kernel choices.
- Each basis column contributes constant, sine and cosine terms to its segment and joined neighbors. Matrix rows are observers. Columns are expansion unknowns. `model_loads` returns ohms per segment. Assembly divides that value by normalized length and subtracts it from the local constant and cosine responses.
- The voltage drive in V/m is −V divided by segment length in metres. The solve gives expansion coefficients in A/m. Applying the basis and multiplying by wavelength gives local A, B and C in amperes. Center current is A + C. Center line charge in C/m is jB divided by frequency in Hz and wavelength in metres.
- `field` takes radians and returns complex θ and φ components of rE in volts before propagation to the requested range. `fields` takes Cartesian points in metres and returns E in V/m and H in A/m for ordinary free-space wires. Near-field arrays cross the host boundary at this interface.

## Historical choices

The [immutable profile](../necneo/kernels/profile.py) retains distinct constants from the [recovered January 1981 source](../compatibility/printed/README.md). Source locations below identify the relevant routines in the hosted listing.

| Routine | Convention |
| --- | --- |
| MAIN | Wavelength is 299.8 divided by frequency in MHz. Simple soil uses εᵣ − j 59.96 σ λ. |
| SBF, TBF | End caps, connectivity and the small-segment polynomial for 1 − cos(2d) when d ≤ 0.015. |
| INTX, HFK, TEST | Three- and five-point Romberg tests at 10⁻⁴, up to 65,536 subdivisions. INTX removes the diagonal singular term analytically. |
| EKSC, EKSCX, EFLD | Wire field factor j 4.771341189. At and beyond KH the lumped element uses 376.73 Ω. |
| LOAD, ZINT | LD 0–5, including the distributed conventions, the independent reactive constant 1.883698955 × 10⁹ and all three conductivity ranges. |
| FFLD, RDPAT | Radiation multiplier −j 29.97922085 on the integrated segment functions, with π = 3.141592654. Gain uses 376.73 Ω. Angles use the listing's separate degree and radian factors. |

The currently supported kernels cover straight wire pieces with explicit joins, free space, perfect ground and simple finite ground. Extended wire interactions require equal radii. The near-field path excludes on-axis and interior points, ground and extended wires. Sommerfeld ground and surface patches remain outside this kernel. A fixed-topology derivative cannot describe a connection change, a KH crossing or a change in the adaptive integration path.

## Unrounded comparison

The [14 pinned inputs](../compatibility/trace_1981/README.md) exercise 617 segments, 38,029 complex matrix entries and 38,008 directions including both polarizations. Each input has one gap source, one frequency and one pattern. The [test](../tests/test_kernels_trace.py) verifies the native array hashes, then independently assembles and solves each model. The field comparison includes every direction before range propagation. All relative differences use the full native array norm.

| Worst observed difference on one single-thread CPU run | Value | Input |
| --- | ---: | --- |
| Basis, relative | 1.22 × 10⁻¹⁴ | short dipole |
| Bare interactions, relative | 1.06 × 10⁻¹⁴ | length_100 |
| Matrix, relative | 1.32 × 10⁻¹¹ | short dipole |
| Drive, relative | 2.07 × 10⁻¹⁶ | short dipole |
| Expansion coefficients, relative | 6.06 × 10⁻¹¹ | horizontal_g1 |
| Center currents, relative | 6.06 × 10⁻¹¹ | horizontal_g1 |
| Feed impedance, absolute | 1.37 × 10⁻⁹ Ω | horizontal_g1 |
| Complex rE, relative | 6.07 × 10⁻¹¹ | horizontal_g1 |

The largest normwise backward error was 1.82 × 10⁻¹⁶. The [earlier independent assembly](../compatibility/trace_1981/stages.tsv) reached a relative coefficient discrepancy of 0.00828 on the same set. These are regression measurements. The sample is too narrow to establish a general compatibility rate or physical accuracy.

## Reproduce

Ordinary [offline tests](../tests/test_kernels.py) use the committed public wire fixtures and recorded native port values. Their extra LD and near-field controls use an 11-segment, 0.5 m vertical dipole centered at the origin, 0.001 m radius, 149.9 MHz and 1 V on segment 6. For each LD control apply one card on segment 6 and read unit 98 from the diagnostic build. The NE and NH controls use the unloaded model at x = 0.02, 1.12 and 2.22 m, y = 0.01 m and z = 0.15 m. They check printed magnitudes and phases, including a point beyond KH.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_kernels
```

For the full comparison use an existing [trace replay](../compatibility/trace_1981/README.md#trace-and-reproduction) directory or generate one with the pinned builds. Only trace generation needs the native toolchain.

```sh
export NECNEO_TRACE_1981=.build/trace-1981
.venv/bin/python -m unittest tests.test_kernels_trace
.venv/bin/python -m tests.test_kernels_trace "$NECNEO_TRACE_1981"
```

The last command emits one TSV row per case. The test bounds isolate regressions on this specific sample and remain independent of printed report tolerances.
