# Accounting for power above a flat interface

Two distinct paths carry power away from a driven antenna above earth.
The upper hemisphere sees radiation from the antenna interfering with
its reflection. Across the interface there can also be substantial flux
from modes that decay exponentially through air. A far-field calculation
alone misses that channel.

The [comparison](protocol.md) fixes the currents. This isolates radiation,
transmission and their height sensitivities from changes in the current
distribution when moving an actual antenna.

## What gets missed

The flat panel 12 mm above seawater supplies the clearest example.
At 1 A peak the sky gets **0.277 mW**. Another 1.197 mW enters the
water from waves propagating in air and **86.621 mW** from waves
evanescent in air. Leaving out the latter would miss 98.3% of the
accepted work for this current.

The [recorded tests](evidence.json) also combine that panel and a
tilted one with arbitrary relative magnitude and phase. The flux
comparison uses [earlier angular transforms](../../assembly/ground/spectrum.py).
The work comparison and height derivative use a separate
[spatial field evaluation](../../assembly/ground/panels.py).
The flux and balance columns use the worst normalized power discrepancy
over all complex drives. The signed height derivative uses the spectral
norm of the difference divided by the floored reference norm. The last
two columns are deliberate errors in the power calculation. The maximum
permitted imbalance is 0.001.

| Lower medium | Each flux | Work balance | Height derivative | Drop cross terms | Drop evanescent flux |
| --- | ---: | ---: | ---: | ---: | ---: |
| Air | 5.63e−15 | 9.08e−14 | 8.01e−13 | 7.42 | 9.08e−14 |
| Perfect plane | 2.42e−15 | 3.08e−12 | 7.13e−12 | 0.238 | 3.08e−12 |
| Soil | 4.21e−8 | 3.79e−8 | 3.19e−8 | 3.09 | 0.931 |
| Seawater | 1.06e−10 | 2.33e−9 | 6.70e−9 | 1.47 | 0.985 |

Going from order 8 to 12 moved the powers by at most 2.51e−6 and the
derivative by at most 1.57e−6 under the [specified norms](protocol.md).
The largest imbalance for the weakest drive was 1.88e−8.

## A round conductor with an analytic transform

On a vertical cylinder 80 mm tall with a triangular 1 A pulse, ring
averaging gives a Bessel function and integration along the axis gives
a squared sinc. This reduces the [independent calculation](study.py)
to scalar quadrature. For a current centre 55 mm above the interface,
the through-plane power carried by evanescent waves in air changes
rapidly with height. The propagating component stays constant.

| Lower medium | Sky (W) | Through plane, propagating (W) | Through plane, evanescent (W) | Evanescent height slope (W/m) |
| --- | ---: | ---: | ---: | ---: |
| Soil | 0.3692 | 0.2660 | 1.2276 | −19.20 |
| Seawater | 0.8246 | 0.1433 | 0.5832 | −11.35 |
| Lossless, relative permittivity 4 | 0.2410 | 0.2655 | 0.9565 | −9.11 |

All powers and slopes agreed with the analytic-transform reference
within 3.62e−8 relative to the protocol scales. The largest order
change was 2.15e−6. The lower lossless medium is a check of the
transmission formula. It absorbs no power.

## Reflected waves in Cartesian coordinates

For horizontal unit vector $d$, let $n^\pm=(u d,\pm\mu)$,
$u=\sqrt{1-\mu^2}$, $s=\hat z\times d$, and
$p^\pm=\pm\mu d-u\hat z$. With peak phasors and $\exp(+j\omega t)$,
let $v=\sqrt{\epsilon-1+\mu^2}$ on the outgoing branch. The
[reflection coefficients](../../physics/earth/derivation.md) are
$r_s=(\mu-v)/(\mu+v)$ and $r_p=(\epsilon\mu-v)/(\epsilon\mu+v)$.

For an outgoing field at $n^+$, the [sky calculation](../../../antsolve/solvers/joint/_sky.py)
asks the ordinary free-space field evaluator for both $n^+$ and $n^-$.
It adds the upward field to the downward field after reflection.
The reflected $s$ amplitude scales by $r_s$. The $p^-$ amplitude scales
by $r_p$ and appears along $p^+$. For a transverse input $E$ and
$h=u d$, this is

$$
E'_h=r_s E_h+\frac{2(\epsilon-1)}
{(\mu+v)(\epsilon\mu+v)}h(h\cdot E_h),\qquad E'_z=r_p E_z.
$$

The coefficient of $h(h\cdot E_h)$ equals $-(r_s+r_p)/u^2$. The
simplified expression preserves the field and its direction derivative
at zenith, where $d$ alone is undefined. The same mapping acts on
reception, with directions interpreted as arrival directions. A perfect
plane simply reverses both horizontal components. Matched air gives
zero reflection.

## Two independent flux integrals

With $F=r\exp(+jkr)E$, sky power is
$\int_{n_z>0}|F|^2\,d\Omega/(2\eta)$.
For downward flux, [transform](../../../antsolve/solvers/joint/_ground_modes.py)
the solved currents against the two downward polarizations and sum
**complex** contributions from all conductors before squaring.
[Transmitted admittances](../../../antsolve/solvers/joint/_spectrum.py)
weight these squared amplitudes separately on the propagating and
evanescent parts of the [spectrum](../../assembly/ground/README.md#power-for-every-drive).

These two parts describe how the waves travel **in air**. A wave that
decays in air can propagate in a lossless substrate when
$1<u<\sqrt{\epsilon}$. In that case downward power crosses the interface
without heating the substrate.

A common horizontal translation only adds a shared phase. The integrated
powers use coordinates relative to the first horizontal shift for
accuracy. Individual field requests keep their absolute phase.
Translations of a single body differentiate its downward transform
by the multiplier $jk(ud,-\mu)$. Each transmission derivative uses
$\delta |B|^2=2\operatorname{Re}(B^*\delta B)$ after summing the fields.
Recomputing bounded batches for the two-row Jacobian keeps the angular
tables out of the PyTorch graph. The quadrature rule stays fixed during
this first derivative.

## Equivalent magnetic currents on a detached solid

On a closed surface let $m=M/\eta$ in the same basis as $J$. On each
downward ray, $n^-\times s=-p^-$ and $n^-\times p^-=s$. Thus the
[two polarizations](../../../antsolve/solvers/joint/_equivalent.py)
of $J-n^-\times m$ have columns

$$
\begin{pmatrix}B_s & -B_p \\ B_p & B_s\end{pmatrix}
\begin{pmatrix}J\\m\end{pmatrix}.
$$

The projections use ordinary products even for complex evanescent
directions. Conjugation enters when evaluating flux. In the receive
test the magnetic current pairs with $-\eta H$. When computing real
work, electric and magnetic terms both enter with positive sign.

Five [focused tests](../../../tests/joint/test_sky.py) passed on
prescribed currents. They check the Cartesian cross product on real
and complex rays, dual electric and magnetic sources, the perfect
image, reception from a lossy interface, free-space power, and
derivatives of the mixed power split. The gradient test compares
forward and reverse modes with a centred perturbation of both
position and complex coefficients. Two mixtures of sheet currents
and equivalent currents on a tetrahedron also satisfied

$$
P_{\rm sky}+P_{\rm prop}+P_{\rm evan}
=P_{\rm free}+\tfrac12\operatorname{Re}(c^H Z^r c)
$$

within a relative tolerance of 1e−5 and absolute tolerance of 0.1 nW.
The reflected-work calculation shares the downward transforms and
ground quadrature. These checks isolate signs and interference. They
do not measure the accuracy of a particular wall mesh or the power
absorbed inside a solid. The flux integrals include only fields from
the supplied currents.

## Reproduce

The recorded metal study used `46df419`, with angular spectrum
`d11073e` and source transforms `0d1e60a`. The nine metal field and
power tests passed. The additional magnetic controls used `b422f1f`
with reflected reactions `b01ba1c` and the same spectrum and transforms.
The [evidence file](evidence.json) records the metal study separately.

Run from the repository root. The focused tests use the installed
dependencies. Regeneration of the independent Bessel and adaptive
integration reference also needs SciPy. The replay uses Python's
standard library and the archived spatial work matrices.

In the data file each panel order holds four excitations in protocol
order. Each excitation and each cylinder result holds two triples,
watts and watts per metre. The entries are sky, propagating transmission
and evanescent transmission. `base` and `fine` use orders 8 and 12.
The independent cylinder tolerances are 1e−8 and 1e−11.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_sky
python -m experiments.field.sky.study
python -S -m experiments.field.sky.replay
```
