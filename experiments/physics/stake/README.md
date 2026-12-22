# Current and power on a 2 m bare stake

**The finite-radius tube passes the [proposed impedance and power checks](../../../research/physics/buried-wires.md)
for one normal crossing.** At 7 MHz its impedance differs by about
0.122% from an independent finite-element solution with flat end caps.
The near field is less forgiving. Imposing equal current slopes at the
interface changes impedance by just 46 µΩ yet almost quadruples the magnitude
of the air-side slope. A local current test belongs alongside the port test.

Both calculations use a PEC cylinder of radius 10 mm from $z=-2$ m
to $+10.15$ m. I took the 10 m upper arm to begin at the top of the
drive. The metal continues through the 50 mm drive from 100 to 150 mm
above the plane. Apply a uniform 1 V peak rise along $+z$ and measure
the spatial mean current on that span. The soil has $\epsilon_r=13$,
$\sigma=0.005$ S/m, perfect contact and no jacket. All results are
calculations. No measured data or external solver output enter the study.

| Model | $Z$ (Ω) | Accepted (mW) | Upward (mW) | Into soil (mW) |
| --- | ---: | ---: | ---: | ---: |
| Capped exterior, quadratic finite elements | 93.402 − j15.074 | 5.2173 | 0.5935 | 4.6238 |
| Open sheet, quadratic current on rings | 93.391 − j15.188 | 5.2159 | 0.5932 | 4.6227 |

The [last refinement](evidence/stake.csv) moves each complex impedance
by less than 0.002 Ω, compared with the 0.115 Ω model difference. At 227
tube unknowns, raising order 16 to 22 or doubling the spectral cutoff
changes impedance by less than 0.000012 Ω. Enlarging the finite-element
absorbing layer shifts the capped result by less than 0.000001 Ω. Both finest
power residuals are below $5\times10^{-7}$ of accepted power, inside
the proposed 1% tolerance. These are observed sensitivities, without
a rigorous error bound.

The two [formulations](methods.md) share constants, port geometry and
postprocessing. One solves Maxwell's equations in the exterior. The other
uses an integral equation on the actual circumference with both interface
traces. Neither calls the shipped solver. The observed difference includes end geometry and possible
fields inside an open tube.

## Where current leaves the metal

For $e^{j\omega t}$ write $e=\epsilon_r-j\sigma/(\omega\epsilon_0)$.
In a common axial direction both models recover
$I'_{\rm soil}/I'_{\rm air}\simeq 13-j12.84$ with the slopes free.
This supports [NEC-4 equation 3-45](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=27)
for this geometry. Enforcing that ratio in a separate tube solve has
negligible port effect. Equal slopes violate continuity of radial electric
field. The free charge per metre is
$-I'\epsilon_r/(j\omega e)$, so the soil-side free charge is about
thirteen times the air-side trace. The respective values are
$-66.73-j10.09$ and $-5.13-j0.78$ pC/m. Using $-I'/(j\omega)$ for both would
fold conduction into the apparent charge.

The capped reference carries about $10.44+j1.64$ mA at the surface
and $6.53-j0.27$ mA a metre down. [The leakage table](evidence/leakage.csv)
integrates outward conduction and displacement from the cylinder below
each cut, including its bottom cap. Their sum is the **negative** of
the upward current at the cut. This identity checks signs and bookkeeping,
since the same $H_\phi$ supplies the current and its derivative. The
open tube forces zero current at its rim. The capped calculation still
has $0.082-j0.010$ mA at the junction with the flat end. Treat this
local value as an estimate on the finest mesh.

## Why truncating the soil fails

Upward radiation accounts for about 11.4% of accepted power. Integrating
$\sigma|E|^2/2$ only to 32 m radius and 24 m depth leaves about 11.7%
of accepted power missing. Even a 120 m radius leaves about 3.7%.
[The finite boxes](evidence/boxes.csv) agree locally with Poynting flux
through the disk less power leaving the other soil faces. The missing
loss is mostly fed through the interface **beyond** the disk. The
32 m box uses density 2.5 and the larger ones use 1.25. Their soil-side
flux and heat balances differ by at most 0.000011 mW.

Integrating the full plane in horizontal wavenumber gives the soil column
in the first table. It uses both halves of the antenna, independently of
source work. Omitting the buried current destroys the high-wavenumber
cancellation. Increasing the cutoff from 16 to 128 Bessel periods then
raises the apparent loss from **172 to 225 mW**, consistent with logarithmic
divergence. Including both currents and the leading asymptotic tail leaves
a change below 0.000001 mW. Flux gives a numerical estimate of the
omitted spatial tail. It supplies no rigorous bound on the exterior
volume integral.

## Which dimensions matter

The [controls](evidence/controls.csv) hold the cap positions fixed for
feed changes. The default here uses a separate mesh at density 1.25.

| Capped case | $Z$ (Ω) |
| --- | ---: |
| 50 mm span, center 125 mm | 93.401 − j15.079 |
| 25 mm span, same center | 93.375 − j15.157 |
| 100 mm span, same center | 93.436 − j14.976 |
| 50 mm span, center 175 mm | 93.480 − j15.021 |
| Default feed, upper end at 10.00 m | 91.486 − j23.187 |

Moving the top to 10.00 m changes impedance by **8.33 Ω**. Specify
both endpoint coordinates before comparing solvers. At the other end
the finest capped derivative for increasing burial is
$-8.045+j37.336$ Ω/m. On the density 1.25 mesh, centered steps of
20, 10 and 5 mm approach the differentiated system with approximately
quadratic convergence to 0.00025% relative difference. A tube difference
at 5 mm and density 1 agrees with the finest capped slope within 0.05%.

## Transmission before contact

First check two separated skew segments, with endpoints given in
[transmission.py](transmission.py) in vacuum wavelengths. Compare all nine
products of $1,\sin(kt),\cos(kt)-1$ in both directions before any averaging.
The [three media](evidence/wires.csv) cover matched air, a lossless
dielectric with a second branch point and the study soil. The analytical
contour and real-axis spatial quadrature agree within $3.1\times10^{-13}$
relative in every entry. Raw reciprocity errors stay below $4\times10^{-15}$.
The matched calculation also agrees with the homogeneous dipole.
The same spatial method tests tangential $E,H$ and normal $eE,H$ on the
bare interface for sources on either side, with relative jumps below
$2.5\times10^{-13}$. A separate matched-medium test of the joined
tube reduces the relative matrix error from $4.1\times10^{-5}$ at 32
periods to below $8.1\times10^{-8}$ at 256. Retaining only waves that
propagate in air changes the lossy reaction matrix by **183%** in
Frobenius norm.

## Reproduction and limits

Run from the repository root with NumPy and SciPy. The smaller check
leaves the evidence untouched. The full study regenerates all five
evidence tables.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.stake.study --check
python -m experiments.physics.stake.study --output experiments/physics/stake/evidence
```

This supports a prototype for a bare, perpendicular, straight crossing,
as studied more generally by [Burke and Miller](https://doi.org/10.1109/TAP.1984.1143220).
The next test is to reproduce the free slopes and both power partitions
with the solver's [compact sinusoidal basis](../../../antsolve/solvers/sinusoidal.py)
and a fixed physical feed. Keep the crossing current continuous, release
one slope constraint and compare the one-sided charge traces separately.
Sloping wires, a branched radial hub, contact films and real return leads
all require separate evidence. No design clearance or deck behavior changed.
