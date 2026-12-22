# Cylindrical wire fields for RP 1

[The field kernel](../antsolve/kernels/ground_wave.py) follows GFLD, GWAVE and FBAR in the two pinned NEC-2 builds. Call `field(plan, geom, abc, rho, phi, height)` with one wire solution, the three current coefficient arrays from `Plan.currents` in amperes, horizontal distance and height in metres and azimuth in radians. The three observation coordinates broadcast. The result is a tuple of three complex128 tensors in V/m, ordered Eθ, Eφ and Er. The last component is along the full radius from the origin, including height.

## Historical conventions

RDPAT passes distances in wavelengths and prints GFLD directly. The kernel divides the physical current amplitudes by the wavelength to recover the amplitudes used by CABC. It applies the common phase at the slant range. Zero range is singular.

GFLD uses the ordinary FFLD space wave divided by range in free space or when the magnitude of the relative ground impedance exceeds 0.5 or the range exceeds 100,000 wavelengths. Er is zero there. A fresh perfect-ground run takes this path because the initial impedance ratio is one. The native solver can retain a previous finite soil's ratio after a later GN 1. The kernel assumes a fresh perfect-ground state.

At or below both thresholds, GN 0 and GN 2 use the same Norton formulas with the requested soil. GN 2 affects the solved currents separately. GFLD integrates the segment and image moments along distinct rays, then GWAVE evaluates five field components using the [existing FBAR attenuation function](../antsolve/kernels/ground.py) and the independent factor −188.367j. GFLD projects the local fields into the observation basis. The kernel rejects a Norton observation exactly at a segment center or its image. Scope is wires with a single ground medium.

## Reproduction

The [offline tests](../tests/test_ground_wave_kernel.py) cover public examples, an inclined dipole, the image axis, threshold equality, coordinates, singularities and an observation-position gradient.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_ground_wave_kernel
```

The [diagnostic](../tests/test_ground_wave_kernel_trace.py) needs the two pinned builds and the [recovered study](../compatibility/reproduce.md). It runs each authenticated control in isolated directories with the ordinary solver and a temporary copy instrumented with extra writes. It verifies the timing-independent listing and compares every printed RP 1 row with the PyTorch result. It also compares unrounded complex fields both with the recorded native geometry and currents and with a separate PyTorch solve.

```sh
ANTSOLVE_NATIVE=.build .venv/bin/python -m unittest tests.test_ground_wave_kernel_trace
.venv/bin/python -m tests.test_ground_wave_kernel_trace .build > .build/ground-wave.tsv
```

Per build the sample contains the public test299, ten heights from job 3 of guide01–04 and 84 positions on six inclined-dipole controls. Those controls use free space, perfect ground, lossless relative permittivities 3.99 and 4, and GN 0 and GN 2 with relative permittivity 13 and conductivity 0.005 S/m. At 149.9 MHz the 200,000 m horizontal range reaches the cutoff at zero height and crosses it at 2 m. Each build used the Norton branch 46 times and the space-wave branch 49 times.

All 190 rows matched the printed positions, magnitudes and phases. The table gives the largest relative 2-norm difference of the three complex field components at a single position across both profiles.

| Controls | Native currents | PyTorch solve |
| --- | ---: | ---: |
| Public test299 | 1.31 × 10⁻¹² | 6.40 × 10⁻⁷ |
| Guide job 3 | 1.28 × 10⁻¹² | 9.46 × 10⁻¹³ |
| All Norton points | 5.18 × 10⁻¹² | 5.18 × 10⁻¹² |
| Weak soil at zero height | 2.78 × 10⁻⁷ | 2.78 × 10⁻⁷ |

The weak-soil space wave nearly cancels at the horizon. The test permits 2 × 10⁻⁶ there and for the complete 299-segment solve. The other unrounded comparisons use 10⁻¹⁰. The diagnostic requires exact printed agreement throughout.
