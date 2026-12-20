# Can three independent feeds conserve power together?

One feed at a time, the two models in the [test](protocol.md) give
identical answers even after we delete every interference term between
ports. Driven together, the missing interference produces an error as
large as **893 times the available power** for the strips next to a
dielectric cube. The full calculation closes that same power budget to
$1.92\times10^{-8}$ of accepted work or better for **every complex
mixture**.

## Two strips, three feeds

The 300 MHz fixture has two distinct 40 mm drive regions on one strip
and one on the other. The order is A, B, A. The two A ports share the
same metal mesh object. The solver assembles it once. Each unit-voltage
field supplies one column of the excitation matrix and its transpose
measures the corresponding terminal current.

| Fixed mesh | Weakest input | Radiated | Cube heat | Worst relative imbalance | Without interference |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bare strips | 217.024 nW | 217.024 nW | — | 7.64 × 10⁻¹³ | 910.1 |
| With cube | 221.336 nW | 217.653 nW | 3.683 nW | 1.92 × 10⁻⁸ | 892.5 |

The powers are for the least dissipative voltage vector with a 1 V norm.
With the cube, that vector is approximately (−0.65577, −0.00270,
+0.75495) V peak. The last two columns instead maximize the discrepancy
over all nonzero voltage vectors. They are ratios, so the acceptance
limit is 0.001. A second negative control preserves the self terms and
raises a mutual conductance past its passive bound. The worst accepted
work at unit norm drops to −227.93 µW with the cube.

The [saved responses](strips.json) include all complex matrices and
direct solves for the weakest drive and a second drive with relative
phase. The latter accepts 159.254 µW with the cube. Both fixtures pass
the [predeclared limits](protocol.md). The matrix from a single
factorization agrees with the columns from separate solves within
$4\times10^{-16}$ in relative Frobenius norm. The
[installed tests](../../../tests/joint/test_ports.py) also reconstruct
the columns from three independent single-port problems, reordering the
bodies and making the undriven metal passive.

## How the test covers every drive

For each unit drive, [integrate](forms.py) the solved electric and
magnetic currents over each triangle in NumPy. Construct radiation from
the complex far fields $F_i$ and heat from the solver's exterior
fields on a box enclosing only the cube. With $n$ pointing out of the box,

$$
R_{ij}=\frac{1}{\eta}\int F_i^*\cdot F_j\,d\Omega,
\qquad
C_{ij}=-\oint (E_j\times H_i^*)\cdot n\,dA,
\qquad Q=\frac{C+C^H}{2}.
$$

Let $G=(Y+Y^H)/2$. The peak-phasor factor of one half cancels in the
ratio. The largest absolute generalized eigenvalue of $(R+Q-G,G)$ gives

$$
\max_{v\ne0}\frac{|v^H(R+Q-G)v|}{v^H G v}.
$$

This weights errors in the weak mode by its own accepted work. The
[standard-library replay](replay.py) verifies both matrix inequalities
$-0.001 G \prec R+Q-G \prec 0.001 G$ by Schur complements. It also
checks positivity, the two controls and the direct solves.

We raised the triangle rule from 4×4 to 6×6 and the sphere rule from
8×17 to 12×25. The radiation matrix changed by at most
$5.16\times10^{-13}$ of accepted work. Refining the box from 18×18 to
24×24 nodes per face changed heat by at most $3.16\times10^{-8}$ of
accepted work. Direct extinction-minus-scattering heat agreed with box
flux to within $6.90\times10^{-8}$ of heat for the two extra drives.

This checks the discrete equations on the specified meshes. The field
integrals share the solved currents. Physical feed accuracy and
convergence to a finer mesh are separate questions.

## Round pair

[pair.py](pair.py) takes two solved unit responses in order (1, 0),
(0, 1) for the [straight cylinders](../wirecheck/protocol.md#two-close-wires).
It reconstructs axial and hoop currents directly from the free
coefficients. A backward continued fraction evaluates the same Bessel
ratios used in the [loss model](../../../necneo/solvers/joint/loss.py).
The mean hoop term uses order one. Integrating complex current products
around each cylinder retains phase-dependent heating on each conductor.
The audit checks the same inequalities and returns a JSON-ready record.

```python
from experiments.assembly.ports import pair

report = pair.audit([unit_a, unit_b], conductivity=(58e6, 58e6))
weak = [complex(*z) for z in report["weak_voltage"]]
check = pair.check_mixture(report, system.solve(voltage=weak))
```

## Reproduce

From the repository root, regenerate with the first command or check
the saved matrices with the second. All recorded complex numbers use
`[real, imaginary]` order.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m experiments.assembly.ports.run
python -S experiments/assembly/ports/replay.py
```
