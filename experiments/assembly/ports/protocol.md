# Does every combination of port voltages conserve power?

## A fixture with more ports than conductors

At 300 MHz, place two parallel open PEC strips in free space. Each strip is
20 mm wide along *y* and 320 mm long along *z*. Strip A is centred at the
origin. Strip B is centred at (40, 5, 10) mm. Subdivide each into two by
eight rectangles with alternating diagonals. Apply a uniform axial field
of +25 V/m for one volt peak in each 40 mm span. Use this port order and
measure axial positions **relative to each strip's centre**.

| Port | Strip | Axial span (mm) |
| --- | --- | ---: |
| 1 | A | −40 to 0 |
| 2 | B | −40 to 0 |
| 3 | A | 40 to 80 |

Repeat with a detached, nonmagnetic, 44 mm cube of relative permittivity
$2-0.2j$ at (105, 10, 50) mm. Use two cells per side. Hold these meshes
fixed. This tests energy and wiring of the discrete equations. It cannot
demonstrate convergence to the physical strip or feed.

## Procedure and limits

Let $G=(Y+Y^H)/2$. Peak voltages $v$ supply $v^H G v/2$ watts. Check
$Y=Y^T$ and compare the matrix against direct unit-drive solves and
$I=Yv$ for two additional solves. Use the weakest unit eigenvector of
$G$ and the unit vector proportional to $(1,0.7j,-0.4+0.2j)$. Require
relative residuals below $10^{-9}$ using Euclidean or Frobenius norms.
Resolve at least $10^{-13}$ W of positive accepted power at unit voltage
norm, including in the weakest direction.

Form the radiation matrix $R$ by independently integrating the Fourier
transform of the solved triangle currents and retaining all complex
interference terms. Form the heat matrix $Q$ from the Hermitian part of
the inward Poynting flux on a box centred on the cube, half-width 33 mm.
Use exterior fields of the solved currents, independently of the
extinction calculation. Require positive semidefinite $R$ and $Q$ to
$10^{-13}$ W at unit voltage norm.

Require $|v^H(R+Q-G)v|/(v^H G v)<0.001$ **for every complex drive**.
Check the extreme generalized eigenvalues. Integrate the two additional
drives separately with the solver's own power functions. Apply the same
power budget, checking nonzero heat separately to 1% with a 1 nW floor.
Refine radiation and box quadrature separately. Their last changes must
be below half the applicable budgets. Retain failed or unresolved tests.

Delete only off-diagonal entries of $R$ as a negative control. Require
the all-drive balance check to fail while the single-port powers stay
unchanged. Separately make one mutual conductance twice the geometric
mean of the two positive self conductances. Require this deliberately
nonpassive model to fail despite positive single-port powers.

## Straight round pair

Use the [2.20 mm pair](../wirecheck/protocol.md#two-close-wires), in
perfect metal and copper. Apply the same all-drive, positivity and
interference checks to the two unit responses. Replace box flux with
independent integration of current and heat over each cylinder. Use the
same modal surface impedance law as the loss calculation. Compare
heating of each conductor in a fresh mixed-drive solve to 1% with the
1 nW floor. Use a backward Bessel-ratio recurrence, a Fourier sum around
each ring and Gauss integration along each panel. Keep this numerical
check separate from validation of the local loss model.
