# Oblique wire and open sheet

**The plate rim mattered most for input impedance and the field derivative.**
This [blind prediction](results.csv) uses the [offset protocol](../offset/protocol.md)
at 35 mm separation and 1 V peak. The projected wire crosses the rim
116.67 mm along the wire from the feed. Increasing separation moves only
the plate toward negative $x$.

| Quantity | Prediction | Derivative per metre |
| --- | ---: | ---: |
| $Z$ (Ω) | 12.0271 + j11.7221 | 114.43 + j1061.19 |
| $P$ (V) | −0.362175 − j0.001140 | 22.7054 − j1.6153 |
| $Q$ (V) | −0.737084 − j0.311073 | 23.0526 + j40.1867 |

The [Antsolve line and sheet calculation](../reflector/README.md) uses
50 wire coefficients and [1,456 interior edges](../../../research/physics/conducting-surfaces.md)
on 990 triangles. A rigid rotation and translation of the free-space
dipole preserves its self interactions and mean-current drive. We
recompute the mutual interactions and radiation in global coordinates.
Both [polarizations](../joint/receive-protocol.md) include direct wire
radiation here. If $A i=v$, we solve $A i'=-A'i$ and add
$-jk\hat n_x i_s$ to the sheet part of $i'$ for the outgoing phase.
Coherent integration over the sphere gives 21.3214 mW radiated against
21.3203 mW accepted, a 0.00524% excess.

## What moved the prediction

The [mesh](mesh.py) clips parallel lines to the square. Within 60 mm
on either side of the projected wire the cuts are 12 mm apart, with
steps up to 24 mm along them. Each end interval has extra points at
12% and 45% of its length from the rim. The table gives percent changes
relative to this line prediction, using both complex components for
$F=(P,Q)$. Each row changes one setting.

| Refinement | $Z$ | $F$ | $Z'$ | $F'$ |
| --- | ---: | ---: | ---: | ---: |
| Wire coefficients 29 to 50 | 0.056 | 0.054 | 0.008 | 0.107 |
| Across strip 20 to 12 mm | 0.058 | 0.114 | 0.180 | 0.248 |
| Along strip 36 to 24 mm | 0.254 | 0.469 | 0.072 | 0.817 |
| Rim, add points at 12% | 0.892 | 0.774 | 0.107 | 1.727 |
| Widest outer region, 5 to 8 intervals | 0.243 | 0.417 | 0.034 | 0.671 |

Each individual change is below the protocol target on this scale.
Their sum reaches 1.50% for impedance and 3.57% for the field derivative.
Shared sheet bias remains possible. Further refinement should start at
the rim. The comparison with the tube uses the tube scale.

Raising mutual quadrature order from 5 to 6 changes each quantity by
less than 0.000001%. Centered differences at ±0.2 and ±0.1 mm miss the
field derivative by 0.0208% and 0.00519%, respectively. The CSV marks
each last control with `last=1`. Difference rows keep the central values
and replace only the derivatives.

From the repository root use NumPy, SciPy, PyTorch and a C++17 compiler
with OpenMP. The small check also tests the fields by reception.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.offset_line.test_study
python -m experiments.physics.offset_line.study .build/offset_line
```
