# Ground in the integrated wire experiment

The checkout-only `Galerkin()` calculation now supports a perfectly conducting plane (`GN 1`) and the homogeneous reflection-coefficient approximation (`GN 0`). In both modes the plane is at `z = 0`. The installed NEC-2 calculation is unchanged.

## How the images enter

Reflect each source location and tangent across the plane, keeping its local current coefficients in the original wire order. Subtract its image field from the direct field. The [integrated matrix](../galerkin/sinusoidal.py) does this at every receiving quadrature point. The trial functions, mean current map, drive work and number of unknowns all refer to the original wires.

For `GN 0` the [NEC-2 reflection rules](../../necneo/kernels/wire.py) use the ray from the center of each image segment to the receiving point. The scalar distance includes the receiving radius for wire testing. If `s` is the horizontal unit vector perpendicular to the ray, the electric image operator is `TM I + (TE − TM) s sᵀ`. This symmetric tensor can act on the receiving tangent before projection. Near vertical incidence the existing axial rule applies. In the perfect-conductor case both factors are one.

The [far-field calculation](kernels.py) projects the two complex image components with TM on θ and TE on φ, using the same integrated current moments and normalization as the free-space calculation. The deck's ordinary `RP 0` grid keeps the upper half-space and the NEC-2 horizon tolerance. [Near fields](../../necneo/kernels/near.py) retain the existing Cartesian observation and on-axis conventions. Magnetic reflection exchanges TM and TE. The integrated projector disables the distant-pair approximation on its own copy of the plan. It rejects points below the plane.

`GE 1` controls electrical connections at wire ends on the plane. `GN` selects the environment independently. An elevated model can use `GN -1` after `GN 1`. The experimental path rejects a `GE 1` contact left without an electrical ground. `GN 0` with vacuum parameters, radial screens and the [Sommerfeld/Norton calculation](../../docs/ground.md) remain outside the integrated solver.

## Perfect-ground checks

The [mirror-pair test](../../tests/test_solver_ground.py) solves a separate free-space deck with an explicitly reflected wire and a second drive of opposite voltage. Its upper wire has the same currents, charge and driving impedance as the ground calculation. The additional drive doubles the total accepted power. The test compares complex near and far fields, checks zero tangential E and normal H on the plane, reverses the monopole orientation and repeats the comparison with two internal parts per original interval.

For 1 mm radius wires at 299.792458 MHz and a peak drive of `1 + 0.7j` V on the original intervals, the upper-hemisphere integral gives the following results.

| Model | Accepted power (mW) | Upper radiated power (mW) | Radiated / accepted |
| --- | ---: | ---: | ---: |
| 0.5 m horizontal dipole 0.17 m above the plane | 3.648985 | 3.649002 | 1.00000466 |
| 0.25 m vertical monopole | 13.111344 | 13.111450 | 1.00000811 |
| Sloping monopole to (0.15, 0.05, 0.2) m | 15.811726 | 15.811850 | 1.00000787 |

At 12 and 24 Gauss points in cos θ, each with twice as many azimuths, doubling the upper power agreed with full-sphere integration for the corresponding free-space pair within 1.5 × 10⁻¹⁴ W. The small residual against accepted power remains in these reduced-kernel wire examples.

## Finite-ground checks and limits

The [independent quadrature](../../tests/test_solver_ground_reflection.py) integrates the point-source electric dyad and magnetic curl in NumPy. Two oblique wires at 287.3 MHz exercise both polarizations. The tests use relative permittivity 13 with conductivity 0.005 S/m and relative permittivity 3 with zero conductivity. The control shares the trial functions, geometry and free-space matrix. It independently constructs the reflected matrix, solves for currents and evaluates the fields by spatial integration.

* Changing the quadrature order from 12 to 20 changed the reflected matrix by less than 10⁻¹⁵ in relative Frobenius norm on these examples. The integrated implementation agreed with that matrix within 5 × 10⁻¹².
* Relative Euclidean errors were below 5 × 10⁻¹⁴ for port current, segment currents and far fields and below 1.6 × 10⁻⁸ for the four near-field sites. One site is beyond one wavelength.
* Raising conductivity from 10⁶ to 10¹⁴ S/m reduced the largest relative difference from perfect ground across those measurements from 5.25 × 10⁻⁴ to 5.26 × 10⁻⁸ or less. This limit excludes grazing incidence. At exact grazing the finite-ground TM factor remains −1.
* Fixed-cut derivatives of port impedance and far-field components with respect to height and frequency agree with centered differences for both ground modes.
* For a separate vertical monopole with a `GE 1` contact, every ray to the image center is vertical. The finite-ground image matrix agrees with the perfect-ground image matrix times the single normal-incidence factor `(√ε − 1) / (√ε + 1)` for complex relative permittivity ε.

These checks measure implementation of the selected approximation. For instance, on these oblique wires the relative lack of matrix symmetry `‖Z − Zᵀ‖F / ‖Z‖F` is about 9.3 × 10⁻⁷ with `GN 0` and 1.3 × 10⁻¹⁴ with `GN 1`. Sampling finite-ground reflection from the image center to each receiving point need not preserve reciprocity. No symmetrization is applied. The quadrature checks cover elevated wires. They establish neither the accuracy of a finite-soil connection at the plane nor soil absorption. A finite-ground upper-hemisphere integral alone cannot establish power balance.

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

Run the checks from the checkout root with NumPy and CPU PyTorch installed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m unittest \
    tests.test_solver_ground tests.test_solver_ground_reflection
```
