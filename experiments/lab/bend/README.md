# How much does insulation change a bend?

An insulating jacket can move the **peak charge from one side of a wire to the other**. A calculation that checks only the change in energy can miss this.

Take a smooth circular loop of radius $4a$, where $a$ is the wire radius. Give it an insulating jacket of outer radius $2a$ and relative permittivity 2.3. Prescribe line charge proportional to $\cos\phi$ around the loop. First spread the charge uniformly over each cross section. Then allow it to redistribute around the section at fixed line charge.

The calculated dielectric loading changes by just **0.0072%** when the charge can redistribute. At the positive crest of the line charge, the [density](relaxed.csv) peaks on the outside of the bare bend and the inside of the insulated bend.

| Charge density relative to a uniform sheet | Inside of bend | Outside of bend |
| --- | ---: | ---: |
| Bare | 0.9762 | **1.0276** |
| Insulated | **1.0540** | 0.9874 |

With **constant line charge** instead, redistribution gives the usual electrostatic conductor problem. The insulated bend has **4.40 times** as much charge density on the outside as on the inside. The loading changes by 0.84% on allowing redistribution.

## A straight-wire approximation

Use the [prescribed uniform sheet](protocol.md) to separate the effect of curvature from redistribution. The [reference](reference.csv) gives a dimensionless energy coefficient $g$. Dielectric loading $D$ is the decrease in $g$ on adding the jacket. Compare to the [straight cylindrical solution](../../physics/jacket/annulus.py) at the same axial wavenumber $m/R$, with $m=1$ for one cycle and $m=0$ for constant charge. Percentages below are $100(D/D_{\rm straight}-1)$.

| Loop radius $R/a$ | $D$, one cycle around the loop | vs straight | $D$, constant charge | vs straight |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.448896 | −0.344% | 0.440255 | +12.37% |
| 8 | 0.447270 | −0.144% | 0.416891 | +6.41% |
| 16 | 0.424287 | +0.089% | 0.402448 | +2.72% |
| 32 | 0.406754 | +0.125% | 0.395830 | +1.03% |

The straight approximation is close for the one-cycle test and misses a much larger effect for the constant-charge test. A bend model should check both charge profiles and the variation around the wire.

## What was checked

The [meridian calculation](method.md) matches the core and jacket to decaying toroidal harmonics. The prescribed coefficients were committed before comparison with the separate three-dimensional calculation. The constant-section-potential calculation was a follow-up.

* The [coarse discretization](refinement.csv) differed from the final grid by up to $2.02\times10^{-6}$ in absolute units. Changing radial order, angular order and exterior truncation separately at higher resolution gave absolute changes below $1.2\times10^{-11}$.
* In air, [direct Coulomb integration](checks.csv) agrees with the prescribed potential coefficients within $3.6\times10^{-12}$. A separate [far-monopole normalization](monopole.csv) for the bare equipotential conductor agrees within $6.6\times10^{-12}$.
* Energy is positive in every region of every prescribed case. The largest sampled normal displacement mismatch is below $4.3\times10^{-9}$ of the reference free charge density. The energy derivative with respect to permittivity agrees with a centred difference within $2.2\times10^{-7}$ relative.

These are electrostatic simulations. The one-cycle profile requires imposed charge or section potentials. A single connected conductor in static equilibrium is equipotential around the entire loop. Resonance, current flow, sharp corners and insulation terminations need further tests.

## Reproduce

From a source checkout, the first command checks the saved records with the standard library. Regeneration uses NumPy and SciPy.

~~~sh
python -B -S -m experiments.lab.bend.check
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.lab.bend.study
python -m experiments.lab.bend.relaxed
python -m experiments.lab.bend.vacuum
python -B -S -m experiments.lab.bend.check
~~~
