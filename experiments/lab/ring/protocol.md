# An independent charge calculation on the same bend

Use the [frozen geometry and observables](../bend/protocol.md) in commit
`73c177f`. Represent the loaded potential in three dimensions by the Coulomb
field of two unknown charge sheets. Keep the axial Fourier mode of the
Green function analytically, integrate around each section with a graded
rule, then solve the normal displacement jumps. Independently increase
angular bandwidth and quadrature order. Record the values before comparing
with the calculation using a volume mesh.

For each of the four radii, require absolute changes below $10^{-8}$ in
$g$, $h$ and $D$ for the last two discretizations. Use that same limit on
differences with the volume calculation, reporting disagreements even
if one of the refinements falls short. Check the ring integrals and
their normal derivatives against direct angular quadrature away from
contact. Check reciprocity in the physical area measure and positivity
of the low-order free-charge energy matrix.

As a separate test, let free charge redistribute around each section
while keeping the same total charge per unit length. Find how much this
changes dielectric loading and the local surface field. This probes the
assumption of uniform charge around thin wires. It does not prescribe
the current on a driven antenna.
