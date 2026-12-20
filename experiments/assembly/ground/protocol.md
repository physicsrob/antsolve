# Reflected work on two electric surface currents

Use the [low-wire study](../../physics/lowwire/method.md) convention at 300 MHz,
with peak phasors, $e^{+j\omega t}$, $k=6.283185308(300/299.8)$ rad/m
and $\eta=376.73$ Ω. Air occupies $z>0$. Compare an air continuation,
a perfect electric plane, soil $(13,0.005)$ and seawater $(81,5)$.
Each pair gives real relative permittivity and conductivity in S/m.
Use $\epsilon=\epsilon_r-j59.96(299.8/300)\sigma$.

Prescribe one unit-flux electric edge current per parallelogram.
The four corners are $o,o+a,o+a+b,o+b$ in mm.

| Panel | $o$ | $a$ | $b$ |
| --- | --- | --- | --- |
| Flat | (−17, −12, 12) | (15, 0, 0) | (0, 15, 0) |
| Tilted | (5, −8, 12) | (12, 4, 3) | (−3, 11, 9) |

Split at the diagonal from $o$ to $o+a+b$. On the triangle containing
$o+a$, take $f=(r-o-a)/|a\times b|$. On the other use
$f=-(r-o-b)/|a\times b|$. Coefficients are peak amperes.
Move both panels upward by the same displacement $h$ in metres.

Compute every reflected entry and its derivative at $h=0$, retaining
both orders of each pair. Compare spatial integration of the
[point kernel](../../physics/earth/derivation.md) with direct integration
of the angular spectra of the two currents. Compare the height derivative
with a centered displacement, using 2 and 1 µm steps. For the perfect
plane include a separate explicit mirror in the weak free-space operator.
Integrate radiated and transmitted flux directly, separating propagating
and evanescent waves in air. Compute free-space work from the real part
of the weak operator on the physical mesh. Keep coherent cross terms.

| Test | Limit | Minimum denominator |
| --- | ---: | ---: |
| Matched reflected matrix and slope | Zero | Absolute |
| Perfect image matrix and slope, per entry | 0.01% | 0.01 Ω and 0.1 Ω/m |
| Lossy reflected matrix, per complex entry | 0.5% | 0.01 Ω |
| Lossy height derivative, per complex entry | 1% | 0.1 Ω/m |
| Reciprocity of matrix and slope | 0.00001% | 0.01 Ω and 0.1 Ω/m |
| Each power form under refinement | 1% | 1 µW at unit current norm |
| Work vs outgoing flux, all complex drives | 0.1% | 1 µW at unit current norm |

Use magnitude differences divided by the larger of the fine reference
magnitude and the floor. Compare power forms by the maximum absolute
Rayleigh quotient relative to the reference form with eigenvalues
floored as above. Check the least-work mode too. Require passive work
and flux within 1 nW at unit current norm. Remove the off-diagonals in
flux and omit the evanescent flux separately. Each deliberate error
must fail at least one lossy power check. Keep the last independent
refinement below half its comparison budget. Record unresolved cases.

As an independent check on the angular spectrum, reuse the 500 mm
horizontal tube with radius 1 mm, axis at 3 mm over seawater. Prescribe
the first axial mode $I(x)=\sqrt{1-(x/0.25)^2}$ A, uniform around
each circumference. Compare reflected impedance, common height slope
and three power components with the [Cartesian calculation](../../physics/lowwire/spectrum.py)
under the same lossy limits. This tests the restricted current space.
The solved low-wire model remains a separate control.
