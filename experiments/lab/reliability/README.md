# Does the answer change on the next mesh?

For a doublet at 7.1 MHz, the first cut refinement changed feed
impedance by just **0.0076%**. The predicted effect of a nearby wall
changed by **13.6%**. If the wall is the question, compare the difference
between the loaded and bare solutions at each level.

## One wall, four observables

The [saved doublet solves](../../field/panel/README.md) keep the wire,
1 V drive, 200 mm wall clearance and dielectric fixed. Only the wall cuts
change. Each entry below shows the relative changes over **both** steps.

| Observable | Uniform spacing | More cuts near the line | Requested change |
| --- | ---: | ---: | ---: |
| Loaded input impedance | 0.00756%, 0.00151% | 0.00010%, 0.00003% | 0.5% or 50 µΩ |
| Complex change due to wall | 13.60%, 2.65% | 0.178%, 0.048% | 0.5% or 50 µΩ |
| Complex derivative along +y | 26.09%, 7.35% | 0.693%, 0.234% | 1.5% or 0.0015 Ω/m |
| Heat in wall | 5.55%, 0.96% | 0.506%, 0.214% | 0.5% or 5 pW |

The uniform grids use 4 × 1 × 8, 6 × 1 × 12 and 8 × 1 × 16 intervals.
The concentrated grids use 6 × 1 × 12, 8 × 1 × 16 and 10 × 1 × 16.
This replay borrows half the [wall comparison limits](../../field/slab/protocol.md#primary-comparisons)
for the effect, derivative and heating. It uses the impedance change
limits for total impedance too. On the concentrated grids, the heat
estimate met its target only on the last step. Another refinement
would be needed for two consecutive steps.

## What the check means

[check_refinement](../../../antsolve/solvers/refinement.py) compares real
and complex scalar readings in increasing order of resolution. For
successive values $a,b$ and user-specified limits $A,r$, a step meets
the request when

$$
|b-a|\leq\max(A,r\max(|a|,|b|)).
$$

The report preserves $b-a$ including its phase. Two zeros have zero
relative change. The final two steps must meet the request, even if
earlier steps passed. Any nonfinite comparison leaves that measurement
unresolved. The setup identifier is an assertion by the caller. Keep
the geometry, materials, feed distribution, normalization, observation
location and phase reference fixed. Check other refinement axes
separately. For wire solutions, [mesh_change](../../../antsolve/design/diagnostics.py)
can also check the physical layout and drive directly.

Here are the [recorded heat readings](study.py) in nW, rounded for display.

~~~python
from antsolve.solvers.refinement import RefinementSample, Tolerance, check_refinement

samples = [
    RefinementSample(n, setup="7.1 MHz doublet, 1 V, wall 200 mm away",
                     values={"heat_nW": heat})
    for n, heat in [(1763, 9.80419), (2507, 9.85403), (2915, 9.87513)]
]
report = check_refinement(samples, tolerances={
    "heat_nW": Tolerance(absolute=0.005, relative=0.005)
})
assert report.unresolved == ("heat_nW",)
~~~

## When two small changes still miss the answer

The [prescribed two-wire field](../../field/wall/README.md#an-exact-weak-contrast-check)
gives an independent integral for the material slope of the reaction
at unit permittivity. Keep the 4 × 1 × 8 wall grid fixed and refine only
the [singular integration rule](../../field/low/README.md#what-changes-at-low-frequency).
Use 1% or 0.5 nVA as the change tolerance. These saved runs predate the
[static magnetic correction](../static/README.md). We keep the original
records to exercise the sign and magnitude checks.

* **71 kHz.** At orders 8, 12 and 16 the imaginary component is +28.38,
  −213.53 and −212.30 nVA. Its sign flips and only the last step passes.
  The real component also flips, by just 0.000227 nVA. Its relative
  change exceeds 100%, but it meets the absolute tolerance.
* **7.1 MHz.** Both complex changes are below 0.005%. The finest answer
  still differs by **7.90%** from the integral. All three calculations
  share the same coarse spatial mesh.

A [local field probe](../../assembly/route/local/README.md) shows the risk
of comparing just the endpoints. At 13.875 m on the positive feeder leg,
the real cosine projection of the hoop field takes values +59.33,
−31.73 and +58.26 mV/m on successive wire meshes. Comparing the first
and last gives 1.8%. Both intervening steps exceed 150%. The moving
panel boundaries affect this particular observation.

## Reproduce

Run these from the source checkout. The [replay](study.py) reads existing
records. The [tests](../../../tests/test_refinement.py) include three small
wire solves compared with the signed changes from the design diagnostics.

~~~sh
python -m experiments.lab.reliability.study
python -m unittest tests.test_refinement
~~~
