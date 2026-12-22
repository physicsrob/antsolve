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

| Figure | Minimum mean absolute error | Modern |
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

The [authors, paragraph 32](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=9)
describe a frequency-dependent shift and discuss antenna polarization
and the noise floor. Angle-dependent horn response, source polarization
and measurement errors remain possible. A new measurement of both
launch polarizations, with complex channel calibration and recorded
noise levels, would help separate them.

## Replay

Only a fresh extraction needs Poppler and the [authors' PDF](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf).
The [offline tests](test_phase.py) use the standard library.

~~~sh
python -S -m unittest research.validation.patterns.test_phase
python -S -m research.validation.patterns.phases eyraud.pdf
~~~
