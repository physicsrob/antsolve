# Ground in the integrated wire experiment

The `Galerkin()` calculation supports a perfectly conducting plane (`GN 1`), reflection coefficients with or without a radial wire screen (`GN 0`) and Sommerfeld/Norton ground (`GN 2`). The plane is at `z = 0`. The installed NEC-2 calculation is unchanged.

## How the images enter

Reflect each source location and tangent across the plane, keeping its local current coefficients in the original wire order. Subtract its image field from the direct field. The [integrated matrix](../../necneo/solvers/sinusoidal.py) does this at every receiving quadrature point. The trial functions, mean current map, drive work and number of unknowns all refer to the original wires.

For `GN 0` the [NEC-2 reflection rules](../../necneo/kernels/wire.py) use the ray from the center of each image segment to the receiving point. The scalar distance includes the receiving radius for wire testing. If `s` is the horizontal unit vector perpendicular to the ray, the electric image operator is `TM I + (TE − TM) s sᵀ`. This symmetric tensor can act on the receiving tangent before projection. Near vertical incidence the existing axial rule applies. In the perfect-conductor case both factors are one.

The [far-field calculation](../../necneo/solvers/kernels.py) projects the two complex image components with TM on θ and TE on φ, using the same integrated current moments and normalization as the free-space calculation. The deck's ordinary `RP 0` grid keeps the upper half-space and the NEC-2 horizon tolerance. [Near fields](../../necneo/kernels/near.py) retain the existing Cartesian observation and on-axis conventions. Magnetic reflection exchanges TM and TE. The integrated projector uses the full source field unless a [distance cutoff](controls.md#integrated-wire-calculation) is explicit. It rejects points below the plane.

`GE 1` controls electrical connections at wire ends on the plane. `GN` selects the environment independently. An elevated model can use `GN -1` after `GN 1`. The [connection tests](../../tests/test_solver_ground.py) keep the same current basis on the plane even with `GN -1`. They verify that `GN 0` with unit relative permittivity and zero conductivity produces no image on the tested wire. `GN 2` requires wires strictly above the plane.

## Perfect-ground checks

The [mirror-pair test](../../tests/test_solver_ground.py) solves a separate free-space deck with an explicitly reflected wire and a second drive of opposite voltage. Its upper wire has the same currents, charge and driving impedance as the ground calculation. The additional drive doubles the total accepted power. The test compares complex near and far fields, checks zero tangential E and normal H on the plane, reverses the monopole orientation and repeats the comparison with two internal parts per original interval.

For 1 mm radius wires at 299.792458 MHz and a peak drive of `1 + 0.7j` V on the original intervals, the upper-hemisphere integral gives the following results.

| Model | Accepted power (mW) | Upper radiated power (mW) | Radiated / accepted |
| --- | ---: | ---: | ---: |
| 0.5 m horizontal dipole 0.17 m above the plane | 3.648985 | 3.649002 | 1.00000466 |
| 0.25 m vertical monopole | 13.111344 | 13.111450 | 1.00000811 |
| Sloping monopole to (0.15, 0.05, 0.2) m | 15.811726 | 15.811850 | 1.00000787 |

At 12 and 24 Gauss points in cos θ, each with twice as many azimuths, doubling the upper power agreed with full-sphere integration for the corresponding free-space pair within 1.5 × 10⁻¹⁴ W. The small residual against accepted power remains in these reduced-kernel wire examples.

## Homogeneous reflection checks and limits

The [independent quadrature](../../tests/test_solver_ground_reflection.py) integrates the point-source electric dyad and magnetic curl in NumPy. Two oblique wires at 287.3 MHz exercise both polarizations. The tests use relative permittivity 13 with conductivity 0.005 S/m and relative permittivity 3 with zero conductivity. The control shares the trial functions, geometry and free-space matrix. It independently constructs the reflected matrix, solves for currents and evaluates the fields by spatial integration.

* Changing the quadrature order from 12 to 20 changed the reflected matrix by less than 10⁻¹⁵ in relative Frobenius norm on these examples. The integrated implementation agreed with that matrix within 5 × 10⁻¹².
* Relative Euclidean errors were below 5 × 10⁻¹⁴ for port current, segment currents and far fields and below 1.6 × 10⁻⁸ for the four near-field sites. One site is beyond one wavelength.
* Raising conductivity from 10⁶ to 10¹⁴ S/m reduced the largest relative difference from perfect ground across those measurements from 5.25 × 10⁻⁴ to 5.26 × 10⁻⁸ or less. This limit excludes grazing incidence. At exact grazing the finite-ground TM factor remains −1.
* Fixed-cut derivatives of port impedance and far-field components with respect to height and frequency agree with centered differences for both ground modes.
* For a separate vertical monopole with a `GE 1` contact, every ray to the image center is vertical. The finite-ground image matrix agrees with the perfect-ground image matrix times the single normal-incidence factor `(√ε − 1) / (√ε + 1)` for complex relative permittivity ε.

These checks measure implementation of the selected approximation. For instance, on these oblique wires the relative lack of matrix symmetry `‖Z − Zᵀ‖F / ‖Z‖F` is about 9.3 × 10⁻⁷ with `GN 0` and 1.3 × 10⁻¹⁴ with `GN 1`. Sampling finite-ground reflection from the image center to each receiving point need not preserve reciprocity. The [unequal-radius calculation](radii.md) preserves this finite-ground correction separately. The quadrature checks cover elevated wires. They establish neither the accuracy of a finite-soil connection at the plane nor soil absorption. A finite-ground upper-hemisphere integral alone cannot establish power balance.

## What the two ports see

The [exchange test](../../tests/test_solver_ground_reflection.py) puts a voltage across the original center interval of each oblique wire at 287.3 MHz. It uses two drives, (1, 1) V and (1, −1) V. From the two measured port-current columns form the impedance matrix `Z = V I⁻¹`. A reciprocal two-port has equal complex transfer impedances `Z₁₂` and `Z₂₁`. The table gives the magnitude of the difference divided by the magnitude of their mean. The voltage supports and observation points stay fixed across refinements.

| Ground | Method | 8 intervals | 16 intervals | 32 intervals |
| --- | --- | ---: | ---: | ---: |
| Free space | NEC-2 | 1.78% | 0.429% | 0.107% |
| Perfect | NEC-2 | 2.47% | 0.631% | 0.158% |
| Free space or perfect | Galerkin | <10⁻⁹% | <10⁻⁹% | <10⁻⁹% |
| Homogeneous soil | NEC-2 | 2.28% | 0.575% | 0.144% |
| Homogeneous soil | Galerkin | 0.0146% | 0.00375% | 0.000940% |

At the coarsest resolution over soil, the absolute transfer difference is 0.152 Ω with NEC-2 and 0.00105 Ω with Galerkin. The finite-soil approximation breaks the near-perfect symmetry observed for integrated testing in free space. The discrepancy decreases with refinement in this fixture. Symmetry alone cannot establish either absolute impedance.

## Radial wire screens

A `GN 0` screen changes the matrix and near fields through the impedance at the specular point. The [screen calculation](../../necneo/kernels/terrain.py) uses a radial offset equal to the number of wires times their radius. The projected radius squared plus this offset squared determines whether the ray hits the screen. The ordinary `RP 0` pattern uses the homogeneous reflection coefficients with currents solved in the presence of the screen. Explicitly modeled radial wires, such as those in [guide 10](../../docs/screen-ground.md), are a separate geometry.

The [receiver quadrature](../../necneo/solvers/sinusoidal.py) splits panels where the reflection point crosses the screen rim. For a 0.5 m horizontal dipole 0.24 m above a 32-wire screen of length 0.103 m and wire radius 1 mm, the [independent integral](../../tests/test_solver_ground_integrals.py) gave relative image-matrix error 3.87 × 10⁻¹¹. Leaving those panels unsplit gave 2.55 × 10⁻³ in the same run. Both calculations used seven wire intervals and one metre wavelength.

The [tilted dipole check](../../tests/test_solver_ground_screen.py) uses the existing terrain example. It independently integrates both polarizations for current and field comparisons, including near-field rays inside and outside the rim. A centered vertical monopole has zero radial screen impedance on every wire-to-wire ray. Its currents agree with the perfect-plane solution while its ordinary `RP 0` pattern differs.

## Sommerfeld/Norton ground

At every receiving quadrature point the integrated wire equation uses `E_direct − FRATI E_image + E_correction`, with `FRATI = (ε − 1) / (ε + 1)`. The [source correction](../../necneo/kernels/ground.py) retains the established NEC-2 source rule. The adaptive ROM2 integration uses the full Cartesian constant-current field before projection. For distant pairs the Norton approximation uses the source moment at the image center. Receiver panels split at the squared image distance 0.95 in wavelengths, before the observation-radius shift. The correction for each local `cos − 1` current is the cosine correction minus the constant correction. The integrated tests use the same sinusoidal trial functions and port work as in free space.

The [independent test](../../tests/test_solver_ground_integrals.py) subtracts the free-space matrix to isolate the ground contribution. It integrates a seven-interval horizontal wire with ordinary Gauss panels in Cartesian coordinates, using the same wire geometry and trial functions. It evaluates the supplied SOMNEC grid by Lagrange interpolation in NumPy and uses the separate [cylindrical GWAVE routine](../../necneo/kernels/ground_wave.py) to evaluate the Norton image. The table shows relative Frobenius errors against the 20-point integral at 299.8 MHz for soil with εᵣ = 13 and conductivity 0.005 S/m.

| Wire height | Correction | Default ROM2 tolerance 10⁻⁴ | Diagnostic ROM2 tolerance 10⁻⁷ | Change from 12 to 20 Gauss points |
| --- | --- | ---: | ---: | ---: |
| 0.24 m | Sommerfeld | 7.22 × 10⁻⁵ | 1.62 × 10⁻⁷ | 9.69 × 10⁻⁸ |
| 0.46 m | Both branches | 4.54 × 10⁻⁵ | 1.57 × 10⁻⁶ | 1.01 × 10⁻⁸ |
| 0.58 m | Norton | 2.94 × 10⁻⁷ | 2.94 × 10⁻⁷ | 2.73 × 10⁻¹¹ |

The tighter source tolerance is a diagnostic only. The ordinary solve keeps the historical value. These controls test spatial integration with the chosen ground approximation and share its grid data. They do not independently validate the soil model or the SOMNEC generator. For a larger example, the pinned `horizontal_g2` [smoke decks](../../compatibility/smoke/README.md) both gave `49.824756 − j15.236702 Ω` with integrated testing at 7.15 MHz.

The [dialect tests](../../tests/test_solver_sommerfeld.py) reconstruct `NH` from six offset electric observations for `free` and integrate the reflected magnetic field directly for `fixed-bz`. Both use the same solved current and `NE`. A matching [ground table](../../docs/ground-lifetime.md) must cover the job sequence. Each `GN 2` plan holds frequency fixed. Impedance derivatives for a height change across the Sommerfeld/Norton transition and for lateral displacement across a screen agree with centered differences on the tested cuts. The derivatives follow the selected source integration, interpolation and receiver panels. Tangencies, coincident cuts and changes in those discrete choices can be nonsmooth.

## Terrain and observation modes

The [terrain tests](../../tests/test_solver_terrain.py) run `RP 0–6` on one prepared solution. The angular modes use the [screen and cliff rules](../../docs/terrain.md) with each solver's currents. With identical soil on both sides of a zero-height boundary, the cliff has no effect. The cylindrical `RP 1` calculation returns complex field components at a physical range, including the phase of propagation. The checks exercise both the space wave and the Norton contribution, including the radial component.

Run the checks from the checkout root with NumPy and CPU PyTorch installed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m unittest \
    tests.test_solver_ground tests.test_solver_ground_reflection \
    tests.test_solver_ground_integrals tests.test_solver_ground_screen \
    tests.test_solver_sommerfeld tests.test_solver_terrain tests.test_solver_radii
```
