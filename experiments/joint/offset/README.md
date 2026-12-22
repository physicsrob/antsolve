# What changes when the reflector moves?

Moving the reflector away from the tilted dipole increases reactance
by **1.060 Ω/mm** near a 35 mm spacing. The [circular tube and rectangular
sheet](../../physics/offset_tube/README.md) gave 1.063 Ω/mm. Antsolve uses
4,252 independent edge currents on triangles and predicts this slope
and both complex field slopes in one differentiated solve. **All four
comparisons meet their targets**, including the mesh checks.

| Quantity | Antsolve at 35 mm | Change per mm | Circular reference at 35 mm | Change per mm |
| --- | ---: | ---: | ---: | ---: |
| Impedance (Ω) | 12.0138 + j11.5884 | 0.11402 + j1.06006 | 11.9820 + j11.7103 | 0.11488 + j1.06274 |
| $F_p$ (mV) | −364.227 − j2.866 | 22.868 − j1.351 | −362.116 − j2.033 | 22.734 − j1.583 |
| $F_q$ (mV) | −739.546 − j316.615 | 22.849 + j40.890 | −741.668 − j320.480 | 22.967 + j41.023 |

## What moves

The 500 mm dipole is an open tube along $(0,3/5,4/5)$ with its midpoint
180 mm off the plate center in $y$. About 133 mm of its projection
extends beyond the rim. The plate is a 500 mm square oriented along
$y,z$. Its distance $d$ from the wire axis starts at 35 mm. A positive
change in $d$ moves only the plate in the negative $x$ direction.
At 299.792458 MHz the 1 V peak feed acts across $500/21$ mm of
continuous metal.

The [earlier predictions](../../physics/offset/README.md) used a
line with a triangular sheet and a circular tube with a rectangular
sheet. The new calculation uses the [inscribed polygonal tube](../tube/README.md)
and the same plate mesh as the line calculation. Each shared edge on
both conductors has a free current. The [protocol](protocol.md)
preserves the original comparison limits. The earlier predictions
were already available when choosing the new meshes.

## Differentiating the physical movement

The [study](study.py) differentiates the coupled solve with
`torch.autograd.forward_ad`. This one translation has several complex
outputs. One forward tangent supplies all their slopes. The observation
axis $\hat n=(2,-1,2)/3$ and the [polarizations](../../physics/joint/receive-protocol.md)
stay fixed at the global phase origin.

For $F=\lim_{r\to\infty} r e^{jkr} E$, the plate contribution acquires
the additional phase $e^{-jk\hat n_x \Delta d}$. The derivative of that
factor contributes $-jk\hat n_x F_{\text{plate}}$ to the field slope.
A calculation that varies the currents alone misses this term. The
centered checks repeat the solve after moving the plate in both
directions. The [saved slopes](results.csv) use ohms or volts per metre.

On the reference scale, moving the plate by ±0.2 mm gave a field
slope 0.0210% away from the tangent. The discrepancy fell to 0.00527%
at ±0.1 mm. For the impedance slope the corresponding differences
were 0.000575% and 0.000202%. These steps test the translation
derivative on one mesh. They give no estimate of the remaining mesh
error.

## What changes with the mesh?

The tube has 78 axial intervals and 12 sides. The plate has 990
triangles with cuts near the projection of the wire and at the rim.
The first row compares Antsolve to the circular solution. The next
five rows measure changes from the chosen Antsolve result, varying
one setting at a time. Divide each difference by the magnitude of
the circular result, using both complex field components together.
The [original method](../../physics/offset/protocol.md) calls the
comparison unresolved if any final step exceeds its target.

| Difference (% of circular prediction) | Impedance | Field | Impedance slope | Field slope |
| --- | ---: | ---: | ---: | ---: |
| Antsolve vs circular reference | 0.752 | 0.560 | 0.264 | 0.616 |
| 52 axial intervals in place of 78 | 0.571 | 0.551 | 0.066 | 1.101 |
| 8 polygon sides in place of 12 | 0.174 | 0.163 | 0.094 | 0.304 |
| 20 mm transverse strip spacing in place of 12 mm | 0.058 | 0.114 | 0.180 | 0.248 |
| Omit the extra rim cuts | 0.894 | 0.775 | 0.107 | 1.733 |
| Centered derivative at ±0.1 mm | — | — | 0.000202 | 0.00527 |
| Largest step in the circular calculation | 0.503 | 0.360 | 0.408 | 0.901 |
| Limit | 1 | 2 | 3 | 3 |

The 52-interval tube gives **1.305%** impedance difference from the
circular solution, above the 1% target. At 78 intervals that drops
to **0.752%**. On both meshes the relative difference between
radiated and accepted power is below $4\times10^{-11}$. The input changes
from 21.731 to 21.559 mW. A power check alone would have missed the
need for this refinement.

The largest effects on impedance, field and field slope come from
the plate rim. Leaving out the extra cuts 12% into the outermost cells
puts the impedance 1.607% from the circular result, even with the finer
tube. Axial resolution and rim treatment both matter here. The
individual steps measure local sensitivity. The remaining error in
the common conductor and feed model is unknown.

## Reproduce the comparison

From the checkout root, use the standard library to recompute the
[decisions](comparison.csv) from the two sets of saved complex data.

~~~sh
python -m experiments.joint.offset.assess
~~~

For new solves, use CPU PyTorch, NumPy and a C++17 compiler. The first
command below sets one BLAS thread. Try the small derivative test before
allocating the full meshes. The study allows up to 5 GiB of estimated
dense solve storage per case.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.joint.offset.study --smoke
python -m experiments.joint.offset.study > /tmp/oblique.csv
python -m experiments.joint.offset.assess /tmp/oblique.csv
~~~

The saved runs reused unchanged metal self matrices between cases.
A fresh run rebuilds those from the same coordinates, connectivity,
edge signs, wavenumber and quadrature. Every translation solves for
all currents on both conductors again.
