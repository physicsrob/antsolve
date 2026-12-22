# Current through a bend

Does a round wire conserve current locally when the surface normal changes
and current can flow around the circumference? We checked a patch covering
part of two panels on an 8 mm bend in a 2 mm diameter wire. The prescribed
current contains axial and circumferential components up to angular order 9.

| Check | Result |
| --- | ---: |
| Outward current through all four edges | −0.09878739 − 0.58299254j A |
| Surface integral of divergence | −0.09878739 − 0.58299254j A |
| Relative difference | 2.85 × 10⁻¹³ |
| Relative difference after omitting both side currents | 45.49% |

[The check](check.py) differentiates surface positions by a centered
fourth-order stencil to obtain oriented boundary lengths and surface area.
The enclosed seam has no role in the boundary sum. The area integral uses
the charge coefficients, while the edge integrals use the physical surface
current. This checks local continuity for a prescribed current. The quality
of a solved current still depends on the interaction integrals and mesh.

## Which current crosses a ring?

Let **t** point along the path, **n** outward from the wire, and
**w** = **t** × **n**. The axial scale factor is
$h = 1 - a\,\boldsymbol\kappa\cdot\mathbf n$ for wire radius $a$
and centerline curvature vector $\boldsymbol\kappa$. A surface patch has
area $a h\,ds\,d\phi$. The current and divergence are

$$
\mathbf J = \frac{1}{2\pi}
 \left( \mathbf t\frac{I}{a} + \mathbf w\frac{H}{h}\right),
\qquad
\nabla_S\cdot\mathbf J =
 \frac{\partial_s I + \partial_\phi H}{2\pi a h}.
$$

The current crossing a full ring is the angular mean of $I$ in amperes.
Each axial harmonic shares its endpoint coefficients between neighboring
panels. The mean also has a quadratic term that vanishes at both ends.
An impressed axial field $g(s)/h$ tests the same ring current weighted by
$g(s)\,ds$. For a uniformly driven span this gives the mean current across
the span. The [tests](../../../tests/joint/test_round.py) check this
identity, its derivative with respect to the coefficients, and the zero
axial current at the two open rims.

Holding the straight dipole, elbow and asymmetric doublet geometries fixed,
we compared the current and divergence maps to the
[earlier bend study](../../bends/surface.py) at angular orders 0, 2, 5
and 9. All 38,988 stored entries in the 24 matrices matched exactly
in [this run](balance.json).

## When can two sections share space?

A circular turn with centerline radius $R>a$ and angle less than $\pi$
stays to one side of its start plane. At angle $\theta$ its nearest point
is $(R-a)\sin\theta$ from that plane. Tangent sections therefore meet
only at the intended seam. Longer turns need multiple sections.

For nonadjacent sections and separate tubes, every point in the moving
cross section follows an arc of radius at most $R+a$. The convex hull of
the two end disks encloses the chords. Expanding by the largest sagitta
$2(R+a)\sin^2(\theta/4)$ within the bend plane encloses the arcs.
[Clearance checks](../../../antsolve/solvers/joint/_round_contact.py) search
for a separating plane and subdivide curved pieces as needed. Checking the
whole disks reserves the tube interior. Nested tubes, ambiguous clearances
near oblique rims, and clearances unresolved after bounded refinement are
rejected. This is a geometric noncontact check. Adequate numerical
resolution at a positive clearance requires a separate test.

## Reproduce

Run from the checkout. The comparison to the earlier research needs SciPy.
The installed code and unit tests use NumPy and PyTorch.

```sh
python -m unittest tests.joint.test_round
python -m experiments.assembly.round.check
```
