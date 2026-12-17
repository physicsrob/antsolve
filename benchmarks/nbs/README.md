# Six Yagi measurements as a test of model fidelity

This supplement compares simulations with an external antenna-range experiment. The [free-field](free/) and [fixed-column](fixed/) folders each contain one folded dipole and six Yagis. [nbs.csv](nbs.csv) contains the simulations, references and sensitivity study. Use the `nominal` rows for the decks. `boom` is in wavelengths. None of these models are inputs to the 64-case parity tally.

## Source and observable

Peter P. Viezbicke, [*Yagi Antenna Design*, NBS Technical Note 688 (1976)](https://doi.org/10.6028/NBS.TN.688), [PDF](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf). Section 2 describes the measurement at 400 MHz. Table 1 on printed page 7 gives the parasitic dimensions, spacings and measured gain. Section 3.6 gives the short-array beamwidths and front-to-back comparisons. The [second scan](https://www.govinfo.gov/content/pkg/GOVPUB-C13-abad4b77cb9f7a5c73277d0d4b8b1f7d/pdf/GOVPUB-C13-abad4b77cb9f7a5c73277d0d4b8b1f7d.pdf) helps resolve the columns of the table.

NBS compared each matched antenna to a matched folded dipole at the same height, 3 wavelengths above ground, with low-angle illumination. The report estimates 0.2 dB repeatability and 0.5 dB accuracy. We compare forward power gain to that of the corresponding isolated folded dipole in the same environment, so no 50 Ω mismatch penalty is applied. The simulation uses the transmitting pattern and reciprocity. The reference column uses the tabulated value 12.25 dB for the 2.2-wavelength antenna. The text rounds this to 12.3 dB.

## How to reproduce the nominal comparison

1. Run `reference.nec` and each `yagi_NN.nec` in the same folder. NN counts the reflector, driver and directors. Use θ = 90°, φ = 0° for the forward direction, along +x. Use the total power gain in dBi.
2. Subtract the dipole's gain in dBi from each array's gain in dBi. `reference_dBi` is about 2.222 in the nominal run. `relative_dBd` uses this computed reference. `NBS_dBd` is the measured value. `difference_db` is simulation minus measurement.
3. For beamwidths, refine the deck grid to 0.25° or finer along the azimuth and elevation cuts through +x. Measure the angle between the first crossings 3 dB below forward gain on either side. The study linearly interpolated in dB. The azimuth cut is the E plane. The E-plane front-to-back ratio compares φ = 0° with 180°.

| Elements | Boom in λ | NBS relative dB | Model relative dB | Difference dB |
| --- | --- | --- | --- | --- |
| 3 | 0.4 | 7.10 | 6.77 | −0.33 |
| 5 | 0.8 | 9.20 | 8.97 | −0.23 |
| 6 | 1.2 | 10.20 | 10.17 | −0.03 |
| 12 | 2.2 | 12.25 | 11.96 | −0.29 |
| 17 | 3.2 | 13.40 | 13.07 | −0.33 |
| 15 | 4.2 | 14.20 | 13.82 | −0.38 |

The nominal mean absolute difference is 0.27 dB. All six residuals have the same sign. PyNEC 2.4.1 and our experimental NumPy implementation agree to within 1e−8 dB for this particular forward ratio. Solver agreement is a much weaker statement than explaining the bias against measurement.

| Elements | Quantity | Measured | Simulated |
| --- | --- | --- | --- |
| 3 | E / H beamwidth | 57° / 72° | 58.6° / 88.1° |
| 3 | Front to back | 8 dB | 14.5 dB |
| 5 | E / H beamwidth | 48° / 56° | 47.0° / 57.2° |
| 5 | Front to back | 15 dB | 12.8 dB |

## Reconstruction and sensitivity

Use these as external checks with documented uncertainty. The report does not specify all feed geometry, site parameters or the exact angle for this reconstruction. No parameters were fitted to minimize the discrepancy.

- The nominal run assumes lossless conductors, no boom, a free-space comparison at horizontal incidence, and 21 segments per long straight wire. The driver and reference each have two 0.5λ parallel arms along y, separated vertically by 0.025λ and joined by one segment at each end. A 1 V source excites the middle of the lower arm. The separation and precise feed construction are assumptions. The reference was recalculated for each scenario.
- Table 1 determines parasitic lengths, element diameter 0.0085λ and spacings. The reflector is 0.2λ behind the driver. The first director is one listed director spacing ahead of the driver. The vertical center is at 3λ even in the nominal free-space deck. Wavelength uses the reference engine's 299795637.69272923 m/s convention. Matching hardware, support structure, nearby antennas, terrain and range instrumentation are omitted.
- The remaining PyNEC rows vary the mesh, feed spacing and length, extended kernel, finite conductivity, perfect ground and Sommerfeld–Norton ground. `gap_0.0` replaces the folded driver and reference with straight wires. `conductor` uses 37.2 MS/m for every wire. Real ground assumes relative permittivity 13 and conductivity 0.005 S/m. The angles 1°, 5° and 8° are elevations above the horizon, chosen to test sensitivity. The `tensor_dBd` and beam columns are filled for the nominal case only.
- Changing the long-wire subdivision to 11, 15, 31 or 41 changes the nominal relative gain by at most 0.05 dB in this sweep. Several finer meshes have short segments relative to radius. At 1° elevation over the example soil the worst difference from NBS is 0.37 dB. At 8° it is 1.22 dB. Neither the uncertainty of the original setup nor the beam discrepancies can be eliminated by comparing two implementations of the same equations.

The primary evidence here is the set of measurements published by NBS. The accompanying NEC inputs were generated independently from the tabulated geometry and the assumptions above.
