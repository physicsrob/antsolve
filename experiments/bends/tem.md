# What should a two-wire line look like between the bends?

The first two cosine coefficients of **axial** current agree with the infinite-line prediction within 0.033% of their respective values at heights 4, 8 and 12 m on both wires at level 3. Just below an upper turn, the largest first harmonic points sideways toward the corresponding antenna arm. Both wires still carry opposite total currents. Current crowding around a wire can coexist with zero net common-mode current.

## Infinite-line prediction

Take two infinite parallel perfectly conducting cylinders of radius $a$, distance $2c$ apart, in free space. Measure polar angle $\psi$ on each wire from the direction toward the other wire. For the differential transverse electromagnetic (TEM) mode, the transverse potential solves Laplace's equation. The magnetic field of each travelling wave is the transverse electric field rotated by 90° and divided by wave impedance, with sign set by propagation direction. A superposition in either direction thus preserves the angular shape of $K_z=(\hat n\times H)_z$ whenever the current is nonzero.

The two surfaces are bipolar coordinate levels $\pm\tau_0$, where $\cosh\tau_0=c/a$. The potential is linear in that coordinate, so its normal derivative scales as the inverse metric factor. Equivalently, differentiate the log ratio of distances to the two foci at $\pm\sqrt{c^2-a^2}$. Normalizing the resulting surface current by its angular mean gives the [profile in Boulé, eqs. 37–40](https://arxiv.org/pdf/2305.11827#page=6), with the angle origin shifted from the outer to the facing point. That derivation treats the static transverse problem.

$$
\frac{2\pi a K_z(\psi)}{I_z}
=\frac{\sqrt{c^2-a^2}}{c-a\cos\psi}
=\frac{1-q^2}{1-2q\cos\psi+q^2}
=1+2\sum_{m\ge1}q^m\cos(m\psi),
\qquad q=e^{-\tau_0}.
$$

The last equality sums two geometric series. With $a=1$ mm and $2c=50$ mm, the first cosine coefficients are **4.001601%** and **0.080064%** of the local mean. Every sine coefficient vanishes.

## Finite feeder check

For the [nominal doublet](protocol.md) at 7.1 MHz, take the same cross sections on each mesh, including the quadratic term in the mean current. Rotate the solver's angles to zero facing the other wire, increasing around the path tangent. On both uprights $\psi=\pi/2$ points along $+x$. Divide each complex coefficient by the local complex mean, retaining phase. The table shows the real parts as percentages on the $y=+25$ mm wire at level 3, with angular order 2. On the opposite wire the cosines agree and the sines reverse. [All 30 complex records](evidence/tem.csv) include signed total current in the common $+z$ direction.

| Height (m) | First cosine (%) | First sine (%) | Second cosine (%) |
| ---: | ---: | ---: | ---: |
| 1.01 | 13.18984 | −0.02289 | 0.59055 |
| 4 | 4.00103 | −0.06314 | 0.08005 |
| 8 | 4.00280 | 0.03964 | 0.08009 |
| 12 | 4.00064 | 0.06870 | 0.08005 |
| 14.98 | 2.73931 | 6.08853 | −0.06305 |

At mid-height the first cosine goes from 4.01323% to 4.00443% to 4.00280% as the panel count increases from 98 to 196 to 294. The first sine persists at about $(0.040-j0.024)$%. Each end is different. At 14.98 m, 10 mm below the upper tangent point, the first sine changes from 6.099% to 6.089% in the final step. At 1.01 m, 5 mm above the lower tangent point, the first cosine moves from 13.75% to 13.19% and the sequence is nonmonotone. The near-end values have appreciable discretization uncertainty.

This checks the sign, scale and direction of redistribution. A finite radiating antenna need not carry a pure TEM wave. The ideal profile supplies no error bound for its impedance, terminations or true common-mode response under asymmetric excitation. Normalized ratios would also become unreliable near a current zero.

From the checkout root, use a SciPy environment with the [surface solver](surface.py) build dependencies. The [script](tem.py) uses two integration threads.

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.bends.tem > "$out/tem.csv"
python -m unittest experiments.bends.test_tem
```
