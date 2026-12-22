# NEC-2 Sommerfeld ground tables

The [table generator](../antsolve/kernels/somnec) evaluates the modified Sommerfeld integrals in the [January 1981 listing](../compatibility/printed/README.md). It runs in the backend without a Fortran compiler, external table files or SciPy. A separate reader imports the two historical double-precision formats for diagnostics.

```python
from antsolve.kernels.somnec import generate, interpolate

table = generate(eps_r=13, conductivity_s_m=0.005, frequency_mhz=7.15)
erv, ezv, erh, eph = interpolate(table, [0.052, 0.93, 0.984], [0.43, 0.314, 0.9])
```

## Conventions

* `table.epsc` is the complex relative permittivity. For nonnegative conductivity in S/m, SOMNEC uses εᵣ − j σ (299.8 / MHz) 59.96. Zero conductivity gives a lossless dielectric. A negative second argument supplies the imaginary part of ε directly. For example, `generate(7, -3, 0)` gives ε = 7 − 3j and ignores the frequency. These are generator conventions. The solver handles its GN card state separately.
* Normalized radius is √(ρ² + (z + h)²) in wavelengths. The elevation angle is atan2(z + h, ρ) in radians, measured from the ground plane. Each component includes the historical normalization. The field calculation restores exp(−j 2πr) / r separately.
* `table.regions` holds three complex128 PyTorch tensors. Each has axes (radius, elevation, component), with components in ERV, EZV, ERH, EPH order. The returned tensors belong to the caller. A private cache stores immutable rows for up to eight complex permittivities. A change in frequency that changes ε produces a different cache key.
* `interpolate` broadcasts its two coordinates in float64 and returns four complex128 tensors. Coordinates are differentiable within a fixed interpolation stencil. The discrete choice of stencil and the scalar soil and frequency parameters have no derivative through table generation.

| Region | Radius samples in wavelengths | Elevation samples in radians |
| --- | --- | --- |
| 1 | 11 from 0 in steps of 0.02 | 10 from 0 in steps of 0.1745329252 |
| 2 | 17 from 0.2 in steps of 0.05 | 5 from 0 in steps of 0.0872664626 |
| 3 | 9 from 0.2 in steps of 0.1 | 8 from 0.3490658504 in steps of 0.1745329252 |

INTRP uses region 1 through r = 0.2. At larger radii it uses region 2 through θ = 0.3490658504 and region 3 above it. The PyTorch implementation selects a 4 × 4 stencil per query, shifting the final stencil to fit each axis. It evaluates the historical cubic in radius first, then in angle, including the listing's rounded factor 0.1666666667. Selection is independent of query order. At a shared boundary the original scalar routine could reuse a previous stencil. Callers control the switch to the far-distance ground-wave expression.

## Integral evaluation

The generator computes ten field vectors analytically at zero radius. It evaluates the other 257 positions using scalar double-precision complex arithmetic. Each position has a separate adaptive contour. The integrals use exp(−jωt), so the generator conjugates the input permittivity and conjugates the resulting fields for NEC's exp(+jωt) convention.

* EVLUA uses the Bessel form when z + h ≥ 2ρ. At lower elevations it uses the Hankel form and chooses a path between the two branch cuts or below the branch points.
* BESSEL and HANKEL retain the listing's series truncations, asymptotic approximations and short cosine transitions. SAOA evaluates all six integrands at each quadrature point and uses a large-argument expansion for the difference between propagation factors.
* ROM1 accepts a three- or five-point Romberg estimate when all six components meet the historical test at 10⁻⁴. Its limit is 131,072 subdivisions. GSHANK accelerates the partial sums toward infinity and examines up to 20 pairs of segments per path. Either limit produces a runtime warning and retains the historical final estimate. The table constructor rejects nonfinite output.

## Native records

`read_grid(path_or_bytes)` expects one little-endian GNU sequential unformatted record with four-byte leading and trailing markers, 1,068 complex doubles, the complex permittivity, 12 real doubles and six dimensions. The 1981 `fort.21` payload uses eight-byte integers (17,248 payload bytes). NEC2DX `SOM2D.NEC` uses four-byte integers (17,224 payload bytes). The reader checks framing, dimensions, spacing and finite values. It rejects the Sun-4 single-precision grid, whose shallow-angle spacing also differs. The caller can check `table.epsc` against the requested medium.

The historical solvers read the grid once and accept a relative difference in complex permittivity below 10⁻³. They also convert a negative GN conductivity field to an equivalent positive conductivity using the current wavelength before printing the ground report. A standalone generator call has no GN card history.

## Validation

The [offline controls](../tests/test_somnec.py) check native numerical samples, lossless and negative conductivity, tensor ownership across cache hits, region boundaries, coordinate gradients and malformed records. With a [completed replay](../compatibility/reproduce.md) they also compare every grid value from both profiles for the horizontal dipole, the sloped dipole and manual example 10.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_somnec
ANTSOLVE_STUDY=.build/recovered-run .venv/bin/python -m unittest tests.test_somnec
```

The [native sweep](../tests/test_somnec_reference.py) uses the pinned [1981](../compatibility/printed/README.md) and [NEC2DX](../compatibility/fortran/README.md) builds under `.build/printed` and `.build/reference`. It checks both generator hashes and the hosted NEC source, extracts INTRP into a temporary test program and compiles that program with the pinned GNU compiler and flags. This comparison requires the compiler. The backend and the preceding tests run independently of it.

```sh
.venv/bin/python -m tests.test_somnec_reference --build .build --extra 36 > .build/somnec.tsv
```

The sweep uses nine fixed media, including unit permittivity, a lossless dielectric, direct imaginary permittivity and a high-conductivity sea case. The extra 36 use seed 555 and span a range of conductivities and frequencies. Each medium has 267 grid positions and 1,012 interpolation queries, including 12 explicit locations and 1,000 points from seed 123. Each position returns four complex values. The two native generators agreed exactly across all 45 media on the single-thread CPU run.

| Quantity | Complex values compared | Largest absolute difference |
| --- | ---: | ---: |
| Generated table against each native profile | 48,060 per profile | 6.30 × 10⁻¹⁰ |
| PyTorch interpolation of the native table against INTRP | 182,160 | 0 |
| PyTorch interpolation of the generated table against INTRP | 182,160 | 3.20 × 10⁻¹⁰ |

Both nonzero maxima occurred at εᵣ = 22.21, σ = 0.00059 S/m and 225.923 MHz. Both native generators reported floating-point underflow and denormal flags for one highly lossy sample (εᵣ = 46.46, σ = 2.104804 S/m, 0.88 MHz). The sweep records these flags explicitly. All output grids were finite and the maximum absolute difference for that grid was 5.84 × 10⁻¹². No integration limits were reported.

The sweep checks individual values with an absolute tolerance of 10⁻⁹ plus a relative tolerance of 10⁻¹⁰. These results measure compatibility of the numerical methods on this sample. They provide no independent evidence of physical accuracy or antenna-model coverage.
