# Wire junctions with different radii

This note derives the potential correction on the reduced line. Antsolve adds a local circular-surface term and refines free ends. See the [current results on stepped tubing](default/README.md#radius-steps-and-small-loops) and [direct ring checks](../../tests/test_solver_cylinder.py).

A 1 mm feed wire can meet a 0.7 mm antenna arm at a point. Keep both radii. In the Python design interface give a voltage span an explicit radius when the conductors on its ends differ or have independent trainable radii. A numerical subdivision leaves that physical span intact. The [radius derivative tests](../../tests/test_solver_design.py) check reverse mode and forward mode against centered differences at both equal and unequal values. A [second test](../../tests/test_solver_radii.py) changes the height of a joint and the radius of one leg as a cutoff passes through the reflected interaction. It checks both real and imaginary impedance derivatives over a perfect plane and finite soil.

## One scalar potential at a joint

A current ending on one wire enters its neighbors. Charge conservation requires the signed currents at an ordinary junction to sum to zero. In the weak electric-field equation this also cancels the apparent point charges at that junction. If the receiving wire's radius sets the potential separately on each incident end, the currents can sum to zero and the potential-weighted sum can still be nonzero.

Here is the convention used by the [integrated wire calculation](../../antsolve/solvers/integrals/assembly.py). Let `s` and `t` be arclengths in wavelengths, `u` and `v` the unit tangents, `k = 2π` and `η` the NEC wave impedance. For two local scalar currents `I` and `J`, use the reduced kernel and reaction

```text
Rₐ² = |r(s) − r′(t)|² + a²
Gₐ  = exp(−jkRₐ) / Rₐ
G   = (Gₐᵢ + Gₐⱼ) / 2

D I = dI/ds + I(start) δstart − I(end) δend
B   = jη/(4πk) ∬ G [ k² (u·v) I J − D I D J ] ds dt .
```

Combine point terms by connectivity **before** evaluating the radius-dependent kernel. A wire joint cancels by the current continuity of the trial functions. Keep the small nonzero endpoint terms at NEC open tips. A crossing, a patch contact and a ground image have their own topology. The calculation uses the basis connections and never fuses points by distance.

The [weak integral](../integration/derivation.md) uses the three local functions `1`, `sin(kt)` and `cos(kt) − 1`. Integration by parts exposes edge and corner terms. For the endpoint correction, use the same radius on every leg at the joint, the mean of the incident radii. Any common value cancels on restriction to continuous wire currents. The [source moments](../../antsolve/solvers/integrals/source.py) use endpoint and series evaluations nearby and Gauss quadrature in the smooth region. The reciprocal average uses an ordinary transpose, since the reaction matrix is complex symmetric.

This rule applies to the ordinary direct wire interaction and to its perfect-plane image. The explicit `KH` approximation and the finite-ground correction remain separate. The historical `EK` source is a different kernel. The NEC-2 solver retains its own treatment of wire radii. These are choices within a reduced thin-wire model. They do not resolve the metal surface of a radius transition.

The [single-step power and transfer test](validation/README.md#the-potential-at-the-step) isolates the same junction term on the currents from the `EK` model. This quantifies the difference between the two potential conventions separately from the extended source terms.

## Equal radii and gradient tracking

Use the same reciprocal average for every ordinary pair, including two wires of identical radius. The joint correction is zero at equal radii. Its derivative can still be nonzero when those radii vary independently. Skipping that zero correction in a fixed calculation must leave the average in place.

The [stress case](../../tests/test_solver_radii.py) uses two 14 m vertical wires at 7.1 MHz, 10 mm apart, with one displaced 0.75 m along its axis. Each wire has seven intervals and a 1 mm radius. The two directions of the earlier field integral disagreed on these long, close intervals. Its result also depended on whether the frequency required a gradient.

Galerkin gives `4.036812 − j318.202068 Ω` on these same cuts, with a reactance slope of `−0.02400092 Ω/mm` of axial displacement. The [independent calculation](../integration/lines.md) checks the value and slope. The tests also compare forward mode, reverse mode and centered differences. Agreement at a fixed mesh still leaves the separate question of [mesh convergence](../../docs/solver-architecture-review.md#what-remains-open).

## Check the equation independently

The [three-way test](../../tests/test_solver_radii_weak.py) uses three inclined legs of radii 2.5, 4.0 and 1.8 mm, two intervals per leg and a frequency of 299.8 MHz. Two legs enter the joint and one leaves. It takes the geometry, trial coefficients and constants from the solver. Independent NumPy quadrature samples `G` directly in both coordinates. It explicitly cancels the internal charges and keeps the three free tips. Orders 18 and 24 on eight panels differ by 4.33 × 10⁻¹⁰ in relative Frobenius norm.

| Calculation on this fixture | Relative difference from the order-24 integral |
| --- | ---: |
| Receiver radius alone, separate endpoint terms | 0.110 |
| Reciprocal average, separate endpoint terms | 0.0779 |
| Reciprocal average, all tip charges omitted | 0.0703 |
| Joint cancellation, receiver radius alone | 0.000679 |
| Joint cancellation and reciprocal average | 8.74 × 10⁻¹³ |

The last figure measures agreement on this one geometry. The convergence check on the reference is the more conservative indication of resolution.

## Check a physical feed

The [doublet test](../../tests/test_solver_radii.py) changes both arms of the [shared example](../../docs/solver-interface.md) to a radius of 0.7 mm. It keeps the two 1 mm feed conductors, 50 mm voltage span, 7.1 MHz frequency, endpoints and bends fixed. The 25 original intervals are split into one, two, three and four parts each. The power ratio uses both far-field polarizations on a sphere at orders 12 and 24. The two orders agree within 10⁻¹⁰.

| Treatment | Input impedance at 25 pieces, Ω | Input impedance at 100 pieces, Ω | Radiated / accepted at 25 pieces |
| --- | ---: | ---: | ---: |
| Original one-sided calculation | 340.352 − j952.896 | 335.877 − j950.693 | 1.072394570 |
| Only average with the transpose | 328.530 − j933.378 | 288.553 − j867.938 | 1.000000002 |
| Cancel joint charges and average | 370.730 − j954.187 | 369.178 − j952.194 | 1.000000002 |

Power alone misses the middle row's 76.7 Ω impedance change. With cancellation the change is 2.53 Ω and the successive differences shrink. The [local field study](../galerkin/flux.md) gives another reason to keep conservation, refinement and independent spatial checks separate. These controls do not establish the true impedance of a physical junction.

Run from a checkout with NumPy and CPU PyTorch installed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m unittest \
    tests.test_solver_radii_weak tests.test_solver_radii tests.test_solver_design
```
