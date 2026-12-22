# Why does the cube's cross-polarized null move?

[Eyraud et al., Figs. 7 and 8](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=7)
measured the same polyethylene cube in two polarizations. The
perpendicular channel drops below −50 dBsm at −10°, while the
[centered model](../expanded/materials.md#a-cube-without-a-wire)
puts the null at 0°. **Moving the whole scan by 10° makes its
symmetry worse.** A single receiver roll also misses a basic check
on the sum of the two powers.

## How much of the error must remain?

At 2 GHz the source, target center and vertical axis lie in a mirror
plane of the [79.90 mm cube](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=3).
In Fig. 6 the source is level with the cube and faces a side. In Figs. 7–8
it is 30° from vertical and the cube turns −45°, leaving a diagonal
mirror plane. The incident electric field lies in this plane. Reflection
therefore preserves the vertical received field and reverses the
horizontal transverse field. The latter vanishes in the plane. A
uniform permittivity change preserves these constraints, as do centered
source and receiver arms of finite length with ideal polarization.

On the [10° grid](../expanded/eyraud.csv), clip both measurements and
predictions at −50 dBsm. The sum of the absolute errors at ±a must be
at least the difference between the two readings. For the perpendicular
channel add 18.05 dB at 0° from −31.95 dBsm measured versus the clipped
null. Divide by all 27 angles.

| Figure | Minimum mean absolute error | Antsolve |
|---|---:|---:|
| 6, vertical | 0.39 dB | 0.65 dB |
| 7, vertical | 0.54 dB | 0.92 dB |
| 8, perpendicular | **2.53 dB** | **2.94 dB** |

## Include phase and check the angle labels

[Read the vector paths](phases.py) of both magnitude and phase panels
in [Fig. 6](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=6)
and [Figs. 7–8](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=7).
[Interpolate each stroke](phases.csv) every 1° from −130° to 130°.
Form $m=10^{\mathrm{dBsm}/20} e^{j\phi}$ for data and likewise $d$
for the dashed coupled dipole calculation (CDM). Use Eq. 2 of the paper,
$F=\|d-m\|^2/\|d\|^2$. Bound each clipped phasor by the disc of
radius $10^{-50/20}$. The measured stroke leaves the frame at −11°
and −10°. The dashed one leaves it at 0°, 1° and 2°.

| Figure | Caption F | CDM from drawing | Lower bound for a model symmetric about −10° | About 0° | About +10° |
|---|---:|---:|---:|---:|---:|
| 6 | 0.001 | 0.00127 | 0.02478 | 0.00057 | 0.01855 |
| 7 | 0.013 | 0.01448 | 0.02298 | 0.00229 | 0.01836 |
| 8 | 0.074 | 0.0937–0.0955 | 0.0676–0.0677 | 0.0407–0.0414 | 0.1017–0.1025 |

A symmetric prediction cannot contain the opposite parity component
of the data. For each mirror pair add $|m(a)-s m(b)|^2/2$, with
$s=+1$ for vertical and $s=-1$ for perpendicular. For perpendicular add
the measured power on the candidate axis. Leave unmatched endpoints
free. Divide by measured power across all 261 directions. This gives
a lower bound on F even with the **calculated** power in its denominator.
Indeed, for the allowed component $p$ of $m$, Cauchy–Schwarz gives
$F \ge 1-2\|p\|/\|d\|+\|m\|^2/\|d\|^2 \ge 1-\|p\|^2/\|m\|^2$.
A common phase origin cancels in this test.

The intervals cover clipped samples alone. The Fig. 8 caption remains
outside the reconstructed interval. Sampling only every 10° gives
0.103–0.109. The drawing cannot establish the original complex data
or the exact samples used for scoring. We retain both results.

## Can receiver leakage explain the difference?

* A roll preserves the sum of the two received powers. At ±70° the
  measured sums differ by **2.48 dB**, even though neither component
  is near the plotting floor.
* Even with a fixed complex mixing matrix, adding opposite angles
  cancels the odd input. The ratio of the sums, perpendicular over
  vertical, should be constant. It is −0.190−0.122j at 0°,
  −0.017−0.027j at ±30° and +0.258+0.091j at ±70°.
  A fixed phase reference between the channels rotates all ratios
  together. It cannot remove that variation.

## What if both horns mix polarizations?

[Drive the tilted case twice](cube.py), once in the mirror plane
and once perpendicular to it. Keep both [complex outputs](cube.csv)
for each drive. Compare a receiver angle shift of one sample in either
direction with a roll of either horn by ±arctan(0.1), about 5.7°.
A positive sign adds the perpendicular drive at the source or the
vertical field in the perpendicular receiver. Rotate fields before
computing power. The two mean absolute errors (MAE) use all 27
readings in each cut on the same clipped scale as above.

| Change | Vertical MAE, dB | Perpendicular MAE, dB | Perpendicular at −10°, dBsm | At 0°, dBsm |
|---|---:|---:|---:|---:|
| Measured | | | <−50 | −31.95 |
| Nominal | 0.92 | 2.94 | −33.69 | <−50 |
| Null moved to +10° | 1.71 | 3.80 | −27.96 | −33.69 |
| Null moved to −10° | 2.15 | 1.79 | <−50 | −33.69 |
| Source roll − | 1.27 | 2.01 | −44.13 | −36.19 |
| Source roll + | 0.85 | 3.19 | −28.97 | −36.19 |
| Receiver roll − | 1.39 | 2.35 | −39.30 | −38.27 |
| Receiver roll + | 0.98 | 2.91 | −29.91 | −38.27 |

Moving the null to −10° helps the perpendicular magnitude while
hurting the vertical one. Use 6 × 6 cells per face here. At 4 × 4,
every mean changes by less than 0.03 dB. Both nominal complex channels
agree with the [earlier calculation](../expanded/polyethylene.csv)
on matching meshes. The main comparison retains its 8 × 8 mesh.

Allow fixed **complex** leakage at both ends. Let $z=pp/tt$, using
the two like-polarization responses (first letter transmit, second
receive, $t$ in the incidence plane and $p$ transverse to it). Source
weights $(1,s)$ and receive rows $(1,h)$ and $(q,1)$ give the ratio
of the even components $Q(z)=(sz+q)/(1+hsz)$. With equal channel
calibration and $|s|,|h|,|q|\le L$, subtraction bounds its variation
where both denominator factors below are positive.

$$
 |Q(z_a)-Q(z_0)|\le
 \frac{L(1+L^2)|z_a-z_0|}{(1-L^2|z_a|)(1-L^2|z_0|)}.
$$

For $L=0.1$ the measured change from 0° to ±30° is 0.197 against
a bound of 0.012. The change exceeds the bound for **11 of 12**
usable angle pairs on both meshes. Exclude the ±10° pair because
one magnitude is clipped. The [20 dB isolation check in paragraph 20](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=5)
used a steel sphere. It motivates this example and gives no individual
horn leakage limit for the tilted cube.

The [authors, paragraph 32](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=9)
describe a frequency-dependent shift and discuss antenna polarization
and the noise floor. Angle-dependent horn response, source polarization
and measurement errors remain possible. A new measurement of both
launch polarizations, with complex channel calibration and recorded
noise levels, would help separate them.

## Replay

The [phase](test_phase.py) and [polarization](test_cube.py) tests use
the standard library. A fresh extraction needs Poppler and the
[authors' PDF](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf).
The last command needs the project interpreter and writes both meshes.

~~~sh
python -S -m unittest research.validation.patterns.test_phase research.validation.patterns.test_cube
python -S -m research.validation.patterns.phases eyraud.pdf
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.patterns.cube
~~~
