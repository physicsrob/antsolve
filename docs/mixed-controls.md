# Mixed wire and cube controls

The [replay](../tests/test_mixed_combinations_reference.py) holds geometry, frequency and source fixed while varying the network, ground or field request. The ten synthetic decks use one small geometry. They help locate differences in how NEC-2 combines operations. The [public surface examples](surfaces.md) provide broader geometry coverage.

Two vertical dipoles of length 0.94 m and radius 2 mm flank a 0.20 m cube centred at (0, 0, 0.8) m. Each dipole has seven segments. Six outward-facing rectangles close the cube. A 1 V source drives segment 4. At 149.9 MHz the NEC-2 wavelength is **2 m**, so positions and areas change by different factors when normalized. Each run prints eight RP samples at θ = 15°, 35°, 55° and 75°, with φ = 20° and 110°.

## Native checkpoints

Both the [January 1981 reconstruction](../compatibility/printed/README.md) and [NEC2DX](../compatibility/fortran/README.md) produced these values. The last two columns give the magnitude along the first tangent of patch 1 and the total gain at (θ, φ) = (15°, 20°).

| Control | Change from free space | Feed impedance (Ω) | First tangent (A/m) | Gain (dB) |
| --- | --- | --- | --- | --- |
| `free` | None | 81.2277 − j16.8886 | 0.00098612 | −15.81 |
| `nt` | Reciprocal NT between segments 4 and 11 | 40.0399 − j19.9676 | 0.00059700 | −13.61 |
| `tl` | Straight 50 Ω TL of length 0.43 m between the same segments | 14.0822 − j2.43642 | 0.0026343 | −9.16 |
| `perfect` | GN 1 | 78.7539 − j27.7433 | 0.00084932 | −10.51 |
| `soil` | GN 0 | 79.8877 − j22.7722 | 0.00091354 | −13.64 |
| `sommerfeld` | GN 2 | 78.3015 − j23.5023 | 0.00091840 | −13.44 |

The `near`, `perfect_near`, `soil_near` and `sommerfeld_near` decks add NE and NH before RP. The four observation points use X = −0.14 or 0.13 m, Y = −0.25 or 0.28 m and Z = 1.08 m. They are outside the cube and off both wire axes. The two finite grounds use relative permittivity 13 and conductivity 0.005 S/m.

**The GN 2 magnetic fields depend on the reference profile.** Across all ten decks, the native builds agreed on every decoded table value except the 24 magnitude and phase fields in the four GN 2 NH rows. At the first point they agree on Eₓ = 0.89020 ∠−80.22° V/m. The 1981 build gives Hₓ = 0.0025082 ∠−4.58° A/m. NEC2DX gives 0.0025103 ∠−4.29° A/m.

The difference is visible in NHFLD. The 1981 routine sums wire and surface magnetic contributions via HSFLD and HINTG. For GN 2, NEC2DX instead calls NEFLD six times, displaced by ±0.001 wavelength along each axis, and multiplies the central-difference curl by j × 0.00042246. In this example the physical displacement is 2 mm. Compare the candidate with the build for its input dialect. This study makes no claim about which convention better predicts a measurement.

## Repeat the tests

From a checkout with the Python dependencies installed, run the offline checks with

```sh
python -m unittest tests.test_mixed_combinations_reference
```

With pinned builds in `.build/printed` and `.build/reference`, run the native replay, then optionally compare complete candidate listings with the corresponding native output.

```sh
python -m tests.test_mixed_combinations_reference
python -m tests.test_mixed_combinations_reference --candidate --output .build/mixed-controls
```

Use `--printed` and `--build` to point at alternative locations for the same executables. By default the runner uses a temporary directory. Give `--output` a new path to retain decks, process logs and native reports under `nec/<name>/nec.stdout` and `nec2dx/<name>/case.out`. The candidate writes `candidate.out` beside each successful solve. The command exits unsuccessfully if any requested comparison fails. Native checks use fixed printed checkpoints and paired tables. Candidate checks use the [development criteria](../compatibility/acceptance/criteria.md) on each full listing.

The native runner accepts only the reviewed deck bytes and verifies executable hashes before use. Each deck has 14 wire segments, 6 patches, 26 equations and 676 matrix entries. The checks cover both input dialects, wire-to-cube clearance, source and terminal selections, grid sizes and capacity. The four GN 2 runs each use a fresh, checked SOMNEC table from their own build. This harness is for trusted local controls.
