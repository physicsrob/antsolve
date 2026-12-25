# Cylindrical wire fields for RP 1

Use `RP 1` on a voltage-driven wire model to request electric field
at specified heights and azimuths. For example, this request gives
three heights (1.25, 2.00 and 2.75 m) at each of two azimuths (15° and
52.5°), all at a horizontal distance of 100 m.

```text
CE Cylindrical RP1
GW  1    7  -0.42000  -0.07000   0.30000   0.21000   0.27000   1.24000   0.002
GE
GN  0    0    0    0  13.00000   0.005
FR  0    1    0    0 149.90000  10.
EX  0    1    4    0   1.
RP  1    3    2    0   1.25000  15.00000   0.75000  37.50000 100.
EN
```

## Reading the report

The second and third integers count heights and azimuths. A zero count
means one. Leave the fourth integer and F6 at zero. F1 and F2 give
the starting height and azimuth, F3 and F4 the steps and F5 the positive
horizontal distance. Use nonnegative heights. Height varies fastest.
Each frequency gives one grid of 102-column records.

| Columns | Quantity | Units |
| --- | --- | --- |
| 4–12, 15–21, 24–32 | Horizontal radius ρ, azimuth φ, height Z | m, degrees, m |
| 37–47, 50–56 | Eθ magnitude and phase | V/m, degrees |
| 60–70, 73–79 | Eφ magnitude and phase | V/m, degrees |
| 83–93, 96–102 | Radial E magnitude and phase | V/m, degrees |

The radial field points along the slant range from the origin. On the
[test299 wire](../tests/fixtures/public/test299.nec) at ρ = 1,000 m,
φ = 0° and Z = 1.5 m, both reference programs give
Eθ = 1.2840 × 10⁻⁹ V/m at −17.01°.

## Field calculation

[The field kernel](../antsolve/kernels/ground_wave.py) follows GFLD, GWAVE and FBAR in the two pinned NEC-2 builds. Call `field(plan, geom, abc, rho, phi, height)` with one wire solution, the three current coefficient arrays from `Plan.currents` in amperes, horizontal distance and height in metres and azimuth in radians. The three observation coordinates broadcast. The result is a tuple of three complex128 tensors in V/m, ordered Eθ, Eφ and Er.

### Historical conventions

RDPAT passes distances in wavelengths and prints GFLD directly. The kernel divides the physical current amplitudes by the wavelength to recover the amplitudes used by CABC. It applies the common phase at the slant range. Zero range is singular.

GFLD uses the ordinary FFLD space wave divided by range in free space or when the magnitude of the relative ground impedance exceeds 0.5 or the range exceeds 100,000 wavelengths. Er is zero there. A fresh perfect-ground run takes this path because the initial impedance ratio is one. The native solver can retain a previous finite soil's ratio after a later GN 1. Antsolve rejects that sequence for `RP 1`.

At or below both thresholds, GN 0 and GN 2 use the same Norton formulas with the requested soil. GN 2 affects the solved currents separately. GFLD integrates the segment and image moments along distinct rays, then GWAVE evaluates five field components using the [existing FBAR attenuation function](../antsolve/kernels/ground.py) and the independent factor −188.367j. GFLD projects the local fields into the observation basis. The kernel rejects a Norton observation exactly at a segment center or its image. Scope is wires with a single ground medium.

## Reproduction

The [offline tests](../tests/test_ground_wave_kernel.py) cover public examples, an inclined dipole, the image axis, threshold equality, coordinates, singularities and an observation-position gradient.

```sh
python -m unittest tests.test_ground_wave_kernel tests.test_ground_wave
```

Both [historical comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_ground_wave_kernel_trace.py) matched all
190 printed positions, magnitudes and phases in total. At the horizon
over weak soil, direct and reflected fields nearly cancel. See the
[unrounded comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/ground-wave-kernel.md#reproduction) for the
resulting loss of relative precision.
