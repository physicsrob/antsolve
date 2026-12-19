# A horizontal dipole above ground

This additional test follows the selection of the default solver and block
assembly in `f53b9b0`. We specified the cases and criteria before computing
the reflected spectra. It tests a common use of the solver that the
[free-space cases](protocol.md) do not cover.

Use the same open 0.5 m long, 1 mm radius tube and central 1 V drive over
0.5/21 m. Place it horizontally along x, centered above the origin at
100, 250 and 500 mm at 300 MHz. Compare a perfect conductor and a
homogeneous half-space with relative permittivity 13 and conductivity
0.005 S/m. Include both the Sommerfeld option and the simpler reflection
approximation over soil. For each calculation use 12/3, 24/6 and 48/12
arm/drive cuts. Keep the radius, geometry and voltage support identical.

Build a separate reference from global current modes and transverse plane
waves. For the perfect conductor compare the reflected operator with
the negative mutual block of the independent two-cylinder calculation.
Check that air power plus power crossing into the ground agrees with the
source work, including the evanescent part of the spectrum. Independently
double the current modes from 512 to 1,024 and increase spatial and
angular quadrature orders. Require the image check and energy identities
to agree within 0.01%, and the reference values to move by less than
0.05%. Resolve reference failures before assessing either solver.

Compare complex impedance, the complex field vector consisting of
Eφ at (θ, φ) = (60°, 90°) and Eθ at (37°, 0°), and integrated air
power. Also record how much power remains after subtracting the air
integral from accepted power. The reference uses flux through the
interface for this last comparison. For PEC and Sommerfeld use the
[original](protocol.md) 1%, 1%, 2% budgets on the middle cuts and require
the changes at the fine cuts to be below half those budgets. Treat the
reflection approximation as a comparison to characterize, including
failures. Mesh convergence alone cannot validate that approximation.

## Predictions after selecting the spectral integral

The 500 mm case above now belongs to the development set. Freeze the
[Weyl calculation](spectrum.md) from `f3d3440`, including its overlap
weights and quadrature orders, before this additional check. Use the
same 300 MHz tube and source. Change the height and the material.

| Height | Relative permittivity | Conductivity (S/m) |
| ---: | ---: | ---: |
| 55 mm | 4 | 0.001 |
| 55 mm | 81 | 5 |
| 175 mm | 4 | 0.001 |
| 175 mm | 13 | 0.005 |
| 470 mm | 4 | 0.001 |
| 470 mm | 81 | 5 |
| 900 mm | 13 | 0.005 |
| 900 mm | 81 | 5 |

These synthetic parameters exercise the table, the overlap with the
spectral integral, the old Norton boundary and an elevated antenna.
Repeat the reference energy, mode and integration checks above, adding
panels near grazing incidence to resolve high conductivity. The perfect
image sign and normalization were tested above. Compare `GN 2` on both
solvers, with all three meshes and the same 1%, 1%, 2% limits and
half-budget refinement test. Report every miss. Include the discrepancy
between residual and reference soil power in units of the accepted power
as a diagnostic. Small absorbed powers can have large relative errors.
