# Charge on the inside and outside of an insulated bend

At a bend radius of four core radii, a straight-wire estimate of the
dielectric loading is close for a single cosine of charge around the
loop (−0.34% relative to straight) and considerably worse for constant
line charge (+12.37%). Allowing charge to move round the cross section
changes the loading for that second case by 0.84%. It puts **4.4 times**
as much charge per unit area on the outside of the insulated bend as on
the inside.

These are controlled electrostatic calculations on a closed ring with
smooth surfaces. The [shared geometry and normalization](../bend/protocol.md)
fix $a=1$, $b=2$ and $\epsilon_r=2.3$. The [independent meridian
calculation](../bend/README.md) gives the comparison with straight wire
and the charge densities. A constant line charge with angular
redistribution gives an equipotential conductor. The cosine case
prescribes the amount of charge at each station, requiring an external
constraint. Neither case determines the current on a fed loop.

## A surface-only calculation

Use one Coulomb charge sheet at each circular interface. With $\theta$
measured around a cross section, $\phi$ along the loop, use
$\cos(n\theta)\cos(m\phi)$ for the unknown sheet densities. For fixed
target and source section angles let $r,s$ be the cylindrical radii and
$d$ their distance when the two azimuths coincide. The integral of the
three-dimensional kernel times $\cos(m\phi)$ is

$$
\int_0^{2\pi}\frac{\cos(m\phi)\,d\phi}
{\sqrt{d^2+4rs\sin^2(\phi/2)}} =
\frac4{\sqrt{q}}
\begin{cases}
K(p) & m=0,\\
[(2-p)K(p)-2E(p)]/p & m=1 .
\end{cases}
$$

Here $q=d^2+4rs$, $p=4rs/q$ and the complete elliptic integrals take
the **parameter**, the square of the modulus. The formulas follow by
substituting the half-angle. Differentiate with respect to target
minor radius using [elliptic derivatives](https://dlmf.nist.gov/19.4),
accounting for the parameter convention. [The implementation](charge.py)
retains $1-p=d^2/q$ directly near coincidence and grades the remaining
section integral with $\Delta\theta=\pm\pi t^4$.

For mean normal derivative $K'\sigma$ the inner and outer traces
are $K'\sigma+\sigma/2$ and $K'\sigma-\sigma/2$. Matching displacement
at each interface gives

$$
 (\epsilon_- - \epsilon_+)K'\sigma+
 \tfrac12(\epsilon_-+\epsilon_+)\sigma=\sigma_f .
$$

The right side vanishes on the outer boundary. One solve gives
the response to each free-charge harmonic on the core. For angular
redistribution, solve the resulting core potential system for a
constant section potential, then scale back to the given line
charge. The surface area factor $1+a\cos\theta/R$ is essential
both in this normalization and in the reciprocity check.

## Comparison

The [frozen predictions](predictions.csv) use 12 then 24 angular
coefficients and raise quadrature order from 80 to 144 on each side.
The largest change across these refinements is $1.8\times10^{-13}$.
The maximum difference between the Coulomb and meridian calculations
is $1.09\times10^{-11}$ for the 40 prescribed-charge quantities
and $5.7\times10^{-12}$ for the 40 relaxed quantities. Both meet
the [planned](protocol.md) absolute tolerance of $10^{-8}$.

Replay with the standard library, then regenerate in a research
environment with SciPy if desired. Regeneration tests the normal
derivative and kernel against direct three-dimensional integrals.

```sh
python -S -m experiments.lab.ring.compare
python -m experiments.lab.ring.study --write fresh-ring.csv
```
