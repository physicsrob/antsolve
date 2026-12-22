# Wire and patch tests in the shared solver experiment

This derivation records the earlier line and patch formulation. Antsolve also integrates radial current spreading on rectangular contact cells. See the [current comparison with the box measurements](default/README.md#wire-on-a-box) and the power error that remains.

The wire solver accepts the [resolved patches and connections](../../docs/surfaces.md) of a deck. A patch carries two tangential current densities in A/m. Both solvers keep the NEC-2 magnetic tests on those two directions, including their orientation, jump terms and image rules. With only patches the electric wire block has zero rows. The two solvers then solve the same magnetic system.

## The mixed matrix

The [wire system](../../antsolve/solvers/kernels.py) factors the full matrix once per prepared geometry. A voltage drive has zero entries in the magnetic rows. An incident plane wave supplies the signed magnetic tests along with the selected solver's wire tests. Network calculations retain the surface part of every unit-voltage solution. They combine those currents with the final complex terminal voltages before computing fields.

The NEC-2 path calls the existing [mixed assembly](../../antsolve/kernels/mixed.py). The [integrated path](../../antsolve/solvers/surfaces.py) keeps two distinct coupling blocks.

* **Patch E on wire tests.** At each receiver quadrature point, project the field from each source tangent onto the actual wire direction. Integrate against every supported wire test and multiply by −λ to convert lengths in wavelengths into the voltage convention of the wire equations.
* **Wire H on patch tests.** Keep the NEC-2 magnetic projection and full wire basis. Divide each column by λ and the signed center value of its own basis function. This accounts for the change from NEC-2 expansion coefficients in A/m to the normalized wire coefficients in amperes. The two blocks measure different fields. Neither can be inferred by transposing the other.

Output patch currents are Cartesian triples in A/m. Near and far fields sum the complex wire and patch contributions before the output writer computes magnitudes. The `free` dialect takes the `GN 2` magnetic curl of both electric contributions. The `fixed-bz` dialect uses direct magnetic projection.

## How the attachment is tested

A wire at the center of a face uses the four child patches produced by the geometry interpreter. If the start of a wire touches the face, the first internal piece carries the contact. A contact at the opposite end moves to the last internal piece. The signed current is evaluated at the physical endpoint from the full sinusoidal trial expansion. A center sample or interval average would move the source of the junction current.

The [contact integral](../../antsolve/solvers/contact.py) uses the PCINT square, with half-width `2d` for child area `4d²`. The eight regular functions are the two tangents times the four bilinear child weights. The ninth is the in-plane vector

```text
F(x,y) = (x,y) / [2π(x²+y²)] − (x,y) / (4πd²).
```

Its surface divergence contains a unit impulse at the center and a constant −1/(2πd²). The signed endpoint current multiplies this ninth component. Against a wire test, λ from the voltage integral cancels the factor 1/λ in the normalized junction current.

For a source function `J` on the square, integration by parts gives the following terms in the electric response, before the common field constant. The gradient acts on the observation position. The boundary normal `n` points outward in the plane.

```text
k² ∫ G J dA  +  ∫ ∇G div(J) dA  −  ∮ ∇G (J · n) dl
```

The contact term from the impulse is evaluated at the actual wire endpoint with the same receiving-radius Green distance as the wire. This resolves the charge that cancels the opposite wire-end charge. The remaining surface and edge integrals use four triangles meeting at the attachment and radial Gauss panels graded by the wire radius. The whole joined face supplies one consistent direct field to every receiving wire test. The original collocation calculation keeps the 10 × 10 midpoint source rule and its local diagonal correction.

## What changed under refinement

The [attached cube](../../compatibility/patch_join/README.md) has a 7 m vertical wire and a 1 V drive across its central metre at 14.99 MHz. The table gives input impedance in ohms while preserving that drive width. Each column doubles only the number of wire intervals. The patch geometry stays fixed.

| Direct electric treatment of the joined face | 7 | 14 | 28 | 56 |
| --- | ---: | ---: | ---: | ---: |
| All nine components only on the touching interval | 301.56 + j485.25 | 261.55 + j401.87 | 134.39 + j97.60 | 75.72 − j99.78 |
| Radial term everywhere, bilinear terms only on the touching interval | 300.51 + j482.16 | 339.47 + j545.69 | 337.50 + j541.47 | 286.21 + j455.00 |
| **All nine on every wire test** | **298.49 + j479.34** | **301.95 + j483.66** | **304.26 + j486.56** | **305.35 + j487.95** |

The first two rows were diagnostic runs. The final row is used in the integrated solver. The [Guide 6 cylinder](../../compatibility/models/free/guide06.nec), with two attachments, gave first-port impedances of 17.80 − j117.21, 17.82 − j116.38, 17.75 − j115.21 and 17.67 − j114.18 Ω under the same refinement ratios.

Using the historical 10 × 10 midpoint field throughout the touching interval in the seven-interval Galerkin solve gave 44.49 − j246.89 Ω. At 0.2 wire radii from the attachment, that source grid captured only 1.14% of the independent radial response magnitude. At the historical wire center 25 radii away, the complex responses agreed within 0.3%. The original NEC-2 center-tested solution remains 294.38 + j468.59 Ω.

## Checks and scope

The [measured monopole comparison](validation/README.md#monopole-on-a-conducting-box) varies the top mesh and wire cuts separately on a 100 mm box. Its PEC power test finds 1.5–5.3% excess radiation with Galerkin. Small changes with wire refinement leave the sensitivity to patch size unresolved.

The [direct integral checks](../../tests/test_solver_surface_contact.py) use a separate Cartesian tensor grid and the electric point-source dyad. At seven receiver distances from 0.03 to 200 radii, the largest relative differences were 1.42 × 10⁻⁹ for the eight regular components and 4.05 × 10⁻⁸ for the radial term. For a separate oblique wire above a square at 120 MHz, independent spatial quadrature agreed with the electric and magnetic cross blocks to relative norms of 1.21 × 10⁻¹⁰ and 3.86 × 10⁻⁶. A fixed-cut derivative of input impedance with respect to the attached wire radius agrees with centered differences.

The [program tests](../../tests/test_solver_surfaces.py) cover the ten [Delaware decks](../../compatibility/models/free/), Guides 6 and 9 and the four direct cube fixtures. The shared NEC-2 path reproduced all ten Delaware and four cube listings with timing removed. The checks include physical scaling, wire reversal, explicit subdivision, patch-only scattering, both source types on a single factorization, simultaneous drives through `NT` and `TL`, and the perfect-plane identity against explicit mirrored wires and opposite face normals.

These comparisons assess implementation and refinement. They leave the magnetic patch test, reflected patch fields and reported field projections on their historical approximations. The direct electric attachment rule uses the equal-area PCINT square even for an originally nonsquare face. No patch mesh refinement is implied by wire subdivision. The face integral adds work proportional to the number of connected faces times the number of receiving intervals. These results do not establish the accuracy of a particular physical joint or a converged surface mesh.

Run the focused tests from the checkout root.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m unittest \
    tests.test_solver_surface_contact tests.test_solver_surfaces
```
