# Ground in the integrated wire experiment

The numerical tables isolate the earlier integrated line calculation. Antsolve includes a local surface correction with its image and averages the two directions of the ground reaction for full integration. The [solver guide](../../docs/solver-interface.md) covers the current method and controls.

The `DefaultSolver()` calculation supports a perfectly conducting plane (`GN 1`), reflection coefficients with or without a radial wire screen (`GN 0`) and Sommerfeld/Norton ground (`GN 2`). The plane is at `z = 0`. The installed NEC-2 calculation is unchanged.

## How the images enter

Reflect each source location and tangent across the plane, keeping its local current coefficients in the original wire order. Subtract its image field from the direct field. The [Galerkin assembly](../../antsolve/solvers/integrals/assembly.py) subtracts the integrated image interaction before projection. The trial functions, mean current map, drive work and number of unknowns all refer to the original wires.

For `GN 0` the [NEC-2 reflection rules](../../antsolve/kernels/wire.py) use the ray from the center of each image segment to the receiving point. The scalar distance includes the receiving radius for wire testing. If `s` is the horizontal unit vector perpendicular to the ray, the electric image operator is `TM I + (TE − TM) s sᵀ`. This symmetric tensor can act on the receiving tangent before projection. Near vertical incidence the existing axial rule applies. In the perfect-conductor case both factors are one.

The [far-field calculation](../../antsolve/solvers/kernels.py) projects the two complex image components with TM on θ and TE on φ, using the same integrated current moments and normalization as the free-space calculation. The deck's ordinary `RP 0` grid keeps the upper half-space and the NEC-2 horizon tolerance. [Near fields](../../antsolve/kernels/near.py) retain the existing Cartesian observation and on-axis conventions. Magnetic reflection exchanges TM and TE. The integrated projector uses the full source field unless a [distance cutoff](controls.md#integrated-wire-calculation) is explicit. It rejects points below the plane.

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

* Changing the quadrature order from 12 to 20 changed the reflected matrix by less than 10⁻¹⁵ in relative Frobenius norm on these examples. Subtracting the reference free-space matrix from the full Galerkin matrix gave agreement within 1.6 × 10⁻¹⁰. Testing the image term alone on the lossy fixture gives 5.28 × 10⁻¹¹ against order 36.
* Relative Euclidean errors were below 4 × 10⁻¹³ for port current, segment currents and far fields and below 1.6 × 10⁻⁸ for the four near-field sites. One site is beyond one wavelength.
* Raising conductivity from 10⁶ to 10¹⁴ S/m reduced the largest relative difference from perfect ground across those measurements from 5.25 × 10⁻⁴ to 5.26 × 10⁻⁸ or less. This limit excludes grazing incidence. At exact grazing the finite-ground TM factor remains −1.
* Fixed-cut derivatives of port impedance and far-field components with respect to height and frequency agree with centered differences for both ground modes.
* For a separate vertical monopole with a `GE 1` contact, every ray to the image center is vertical. The finite-ground image matrix agrees with the perfect-ground image matrix times the single normal-incidence factor `(√ε − 1) / (√ε + 1)` for complex relative permittivity ε.

These checks measure implementation of the selected approximation. For instance, on these oblique wires the relative lack of matrix symmetry `‖Z − Zᵀ‖F / ‖Z‖F` is about 9.3 × 10⁻⁷ with `GN 0` and 4.8 × 10⁻¹⁶ with `GN 1`. Sampling finite-ground reflection from the image center to each receiving point need not preserve reciprocity. The [unequal-radius calculation](radii.md) preserves this finite-ground correction separately. The quadrature checks cover elevated wires. They establish neither the accuracy of a finite-soil connection at the plane nor soil absorption. A finite-ground upper-hemisphere integral alone cannot establish power balance.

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

A `GN 0` screen changes the matrix and near fields through the impedance at the specular point. The [screen calculation](../../antsolve/kernels/terrain.py) uses a radial offset equal to the number of wires times their radius. The projected radius squared plus this offset squared determines whether the ray hits the screen. The ordinary `RP 0` pattern uses the homogeneous reflection coefficients with currents solved in the presence of the screen. Explicitly modeled radial wires, such as those in [guide 10](../../docs/screen-ground.md), are a separate geometry.

The [receiver quadrature](../../antsolve/solvers/integrals/soil.py) splits panels where the reflection point crosses the screen rim. For a 0.5 m horizontal dipole 0.24 m above a 32-wire screen of length 0.103 m and wire radius 1 mm, the [independent integral](../integration/ground_controls.py) gave relative image-matrix error 4.65 × 10⁻¹². The calculation used seven wire intervals and one metre wavelength.

The [tilted dipole check](../../tests/test_solver_ground_screen.py) uses the existing terrain example. It independently integrates both polarizations for current and field comparisons, including near-field rays inside and outside the rim. A centered vertical monopole has zero radial screen impedance on every wire-to-wire ray. Its currents agree with the perfect-plane solution while its ordinary `RP 0` pattern differs.

## Sommerfeld/Norton ground

Antsolve uses the [spectral reaction](default/spectrum.md) between elevated
wires over `GN 2` soil. A [separate half-space reference](../galerkin/earth_reference.md)
tests the change. The controls below isolate the table and Norton terms
retained near the surface, at shallow angles, at large horizontal
separations and with explicit `KH`.

In this branch the integrated wire equation uses `E_direct − FRATI E_image + E_correction`, with `FRATI = (ε − 1) / (ε + 1)`. Galerkin evaluates the direct and constant image terms with the same weak integral as in free space. The [source correction](../../antsolve/solvers/integrals/table.py) splits the source at changes of SOMNEC interpolation stencil. Receiver panels follow stencil crossings and the switch at squared image distance 0.95 in wavelengths, before the observation-radius shift. Beyond the switch the Norton approximation uses the source moment at the image center. NEC-2 and the point-field calculation keep their [historical integration](../../antsolve/kernels/ground.py).

The [independent integral](../integration/overlap.py) uses the overlap of two horizontal segments to reduce the dimension of the soil integral. The [comparison](../integration/ground_controls.py) isolates the image matrix for a seven-interval wire at 299.8 MHz with εᵣ = 13 and conductivity 0.005 S/m. Errors are relative Frobenius norms against the order-36 reference.

| Wire height | Correction | Earlier field rule | Galerkin | Reference change from 24 to 36 |
| --- | --- | ---: | ---: | ---: |
| 0.24 m | Sommerfeld | 7.22 × 10⁻⁵ | 2.11 × 10⁻¹⁰ | 5.55 × 10⁻¹⁵ |
| 0.46 m | Both branches | 4.54 × 10⁻⁵ | 1.37 × 10⁻¹⁰ | 6.22 × 10⁻¹⁵ |
| 0.58 m | Norton | 2.94 × 10⁻⁷ | 7.55 × 10⁻¹⁵ | 6.04 × 10⁻¹⁵ |

These controls share grid data with the solver. They check spatial integration and leave the soil model and SOMNEC generator as separate validation questions. On the pinned [horizontal_g2 deck](../../benchmarks/models/horizontal_g2.nec), Galerkin gives `49.824762 − j15.236702 Ω` at 7.15 MHz. The [Guide 10 study](../integration/paths.md#ground-and-the-1981-guide-10-monopole) isolates the larger effect of integrating near-ground radials.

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
