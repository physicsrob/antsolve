# What carries the return current on a pair of insulated wires?

Opposing currents can have different magnitudes even on a perfectly
straight pair. At $k_0D=0.15$, with the [two unequal jackets](protocol.md),
a wave carrying **+1 A and −1.10332 A** on the metal also carries
**+0.10332 A of displacement current** along the line. The return
balance is a consequence of Ampère's law. Nearly all the displacement
term lies in the air, as a [separate field integration](../guided_ref/README.md)
shows.

These are free waves on an infinite pair. The example illustrates the
limitations of forcing the metal currents to cancel. A particular finite
antenna needs a feed and termination to determine the amplitudes of its
waves and the radiation from the line.

## Compare with a uniform line calculation

[The sweep](sweep.csv) calls [DefaultSolver.line_parameters](../../../docs/line-parameters.md)
for each cross section and frequency. It compares the index $p=\beta/k_0$
with a full Maxwell solution on the branch carrying opposing currents.
The imbalance is $|I_1+I_2|/|I_1-I_2|$. Let $D$ be centre spacing,
and take metal radius $0.12D$ and jacket
radius $0.24D$ on each side. With relative permittivities 2.3 and 4,
the transverse approximation gives $p=1.13876$ at every frequency.

| $k_0 D$ | Full phase index | Increase over transverse | Metal current imbalance |
| ---: | ---: | ---: | ---: |
| 0.00001 | 1.13898 | 0.019% | 1.06% |
| 0.001 | 1.13911 | 0.031% | 1.70% |
| 0.01 | 1.13927 | 0.045% | 2.43% |
| 0.10 | 1.13980 | 0.091% | 4.26% |
| 0.14 | 1.14003 | 0.112% | 4.79% |

The same sweep for two identical jackets gives opposite currents of
equal magnitude to numerical precision. Increasing $D$ from 0.625 to
10 at fixed $k_0=0.012$, $a=0.12$ and $b=0.24$ takes the unequal
pair from a 1.43% to a 9.17% current ratio in the last column.
For the [lossy materials](protocol.md), the maximum phase change
is 0.112% and the maximum relative attenuation change is 1.77%
across both sweeps. All 42 rows lie inside the public electrical
spacing limit. These are sample differences for this family.

## Why the imbalance disappears so slowly

Use $D$ as length unit. Let $P$ map line charges to $2\pi\epsilon_0$
times their electrostatic potentials on the cores. Choose the constant
by requiring that the potential at large distance $r$ approach
$-\sum Q_i\log r$. Let $P_0$ be the same matrix with the jackets
replaced by air. The [static calculation](limit.py) expands the potential
in powers of radius and inverse radius about each core. For each cosine
of order $n$ incident at the jacket, the reflected coefficient at the
same radius is the incident coefficient times
$(t-\epsilon_r)/(t+\epsilon_r)$, where $t=\tanh(n\log(b/a))$.
This follows by setting the potential harmonic to zero on the metal
and matching potential and normal electric displacement at the jacket.
A binomial expansion translates the harmonics to the second wire.

For a decaying wave, the distant field contains $K_0(wr)$ with
$w=k_0D\sqrt{p^2-1}$. Its [small-argument expansion](https://dlmf.nist.gov/10.31)
is $-\log r+A$ to leading order, with
$A=\log(2/w)-\gamma_E$ and $\gamma_E$ Euler's constant.
Thus the electric and magnetic potentials each gain a common term
$A\mathbf{1}\mathbf{1}^T$ that multiplies the sum of their sources.

In this limit $Q=(\beta/\omega)I$ by charge conservation. The axial
PEC condition gives $\beta V=\omega L I$ with the inductance obtained
from the corresponding air problem. Combining these relations gives the
leading approximation

$$
\big[P_0+A\mathbf{1}\mathbf{1}^T\big] I =
p^2\big[P+A\mathbf{1}\mathbf{1}^T\big] I.
$$

In the sum and difference basis, the large term $2A(1-p^2)$ appears
only on the sum diagonal. A symmetric section has zero cross term.
With unequal insulation the cross term drives a component proportional
to $1/A$ on the differential branch. That is an inverse logarithm of
spacing in wavelengths. Reducing spacing in wavelengths by orders of
magnitude can still leave a measurable metal current sum.

[The leading calculation](limit.py) finds $p$ by updating $A$ and
solving a two-by-two eigenproblem. Restricting current to $(1,-1)$
gives the public transverse index to within $1.2\times10^{-15}$.
For $k_0D\leq0.001$ in the sweep the unrestricted approximation and
full wave differ by less than $10^{-7}$ in both $p$ and $I_2/I_1$.
The matched expansion is an asymptotic explanation, with no error
guarantee for large spacing, a finite line or material dispersion.

## How the full wave was calculated

With the time and distance factors $\exp(j\omega t-j\beta z)$, put
$h=\eta_0 H$ and $\delta=\epsilon_r-p^2$. Both longitudinal fields
solve $(\nabla_t^2+k_0^2\delta)u=0$. Choose $E_z$ even across the
plane of the wires and $h_z$ odd. Expand them in cosines and sines
about each axis. In a jacket use $J_n$ and $Y_n$ at transverse
wavenumber $k_0\sqrt{\delta}$, enforcing $E_z(a)=0$ and
$\partial_r h_z(a)=0$. In air use only decaying $K_n$ waves. Translate
each outgoing series onto the opposite circle using the
[modified Bessel addition theorem](https://dlmf.nist.gov/10.44).

[The matrix](modes.py) enforces continuity of both longitudinal and
both azimuthal fields. The [field reconstruction](../guided_ref/README.md#independent-field-solution)
follows from the curl equations. Eliminate all but the two axisymmetric
$E_z$ coefficients. Find the zero of this two-by-two determinant,
then use its right null vector to compute $\oint H_\theta\,dl$ at
each core. The [Wronskian](https://dlmf.nist.gov/10.5) gives the core
derivative directly. For context, see [Interaction between Surface
Waves on Wire Lines](https://arxiv.org/abs/2002.10237).

The [five independent predictions](predictions.csv) at $k_0D=0.15$
include both same-direction modes on lossless lines. They were saved
before comparing with a [point-source solution](../guided_ref/results.csv).
Maximum relative differences were $9.45\times10^{-14}$ for phase,
$4.46\times10^{-12}$ for the current ratio and $6.92\times10^{-13}$
for nonzero attenuation. The lossy case at 0.15 slightly exceeds the
public transverse spacing limit. These five cases use only the two
full-wave methods. The search covers the specified branches and
symmetry, without claiming all possible modes.

## Replay

Run the first command with the standard library. Regeneration uses the
research environment with SciPy and PyTorch and one BLAS thread.

```sh
python -S -m experiments.lab.guided.compare
python -m experiments.lab.guided.predict > fresh-modes.csv
python -m experiments.lab.guided.sweep fresh-sweep.csv
```
