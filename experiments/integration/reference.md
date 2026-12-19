# Reference interactions for a pair of wires

Use the conventions in the [wire integration problem](../../research/galerkin-wire-integrals.md). These are ordered $3\times3$ matrices with the receiving radius, before multiplication by $i\eta/(4\pi)$, averaging or junction assembly. They test integration within the specified model.

## One evaluation per geometry

[wire_reference.json](wire_reference.json) contains 12 geometries. Implement a function accepting the keyword arguments `delta, u, v, S, T, a, w` and returning two complex 3 × 3 arrays. Return the matrix and its derivative when the source rotates in place as $\mathbf v(\theta)=\mathbf v\cos\theta+\mathbf w\sin\theta$. The receiving wire and both centers stay fixed, even at a shared endpoint. The parallel case has a nonzero slope.

~~~python
from experiments.integration.score_wire import print_scores
from candidate import evaluate

print_scores(evaluate)
~~~

The JSON fields `M` and `dM` store real and imaginary parts on the last axis. The [scorer](score_wire.py) reports the maximum absolute entry error and the Frobenius error divided by the larger of one and the reference Frobenius norm.

## All first derivatives

The portable archive also contains `derivatives.npz` with 33 cases. To generate that file in a checkout, run the last command below. The first index selects the case in every array except `axes`. All length inputs, including the radius, are in radians. `S` and `T` are half lengths. Values are complex128.

~~~python
import numpy as np

ref = np.load("derivatives.npz", allow_pickle=False)
i = list(ref["labels"]).index("parallel")
geometry = {k: ref[k][i] for k in ("delta", "u", "v", "S", "T", "a")}
M = ref["M"][i]                              # (3, 3)
dM = dict(zip(ref["axes"], ref["dM"][i]))   # 12 matrices
~~~

| Array axis | Change with all other inputs held fixed |
|---|---|
| `dx, dy, dz` | Cartesian component of receiver center minus source center |
| `rx, ry, rz` | Right-handed rotation of the receiver tangent around the indicated Cartesian axis, about the receiver center |
| `sx, sy, sz` | Same rotation applied to the source about the source center |
| `S, T, a` | Receiver half length, source half length or receiver radius |

The rotation derivative is per radian. For rotation about $\mathbf e$ the tangent variation is $\mathbf e\times\mathbf v$. The JSON tilt derivative corresponds to the generator $\mathbf e=\mathbf v\times\mathbf w$. In the archive `dM` has shape `(33,12,3,3)`. [derivatives.py](derivatives.py) also provides `audit(jacobians)`. Pass a function accepting a list of geometry dictionaries and returning two arrays with the same shapes as `M` and `dM`. It recomputes the reference with extended precision. For each derivative the scaled error divides the largest absolute entry error by the larger of one and the largest absolute entry in that reference derivative.

## Reproduce with NumPy

Run these commands from the repository or unpacked archive root. Regeneration needs at least 64 significand bits in NumPy long double. Scoring the stored data works in ordinary double precision.

~~~sh
python -m experiments.integration.wire_reference
python -m experiments.integration.verify_reference
python -m experiments.integration.derivatives derivatives.npz
~~~

[wire_reference.py](wire_reference.py) integrates both the direct dyadic field and an integration-by-parts form with endpoint charges. Both use the same quadrature. The outer panels resolve both source endpoint projections and the closest line approach. The inner change of variable $t=t_0+b\sinh y$ resolves the narrow kernel at closest approach. Rotation differentiation takes place under the integral. `check_abs_max` stores the larger of the order 20 to 32 change and the disagreement between the two order-32 expressions. [verify_reference.py](verify_reference.py) also interchanges the segments, checks parity under reversal and uses five-point rotation differences at two step sizes.

The 33-case reference differentiates the weak form with fixed fractional coordinates on each wire, including the change of basis weights and endpoint terms with length. It checks orders 14 and 20 before export. The reported differences test convergence and implementation consistency. They are numerical estimates.
