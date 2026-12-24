# Geometry optimization check

For new work, use the [wire design guide](design.md#keep-the-cuts-fixed-while-changing-dimensions) to differentiate physical dimensions with a bound solution. This earlier experiment exercises the lower-level tensor path.

**Continuous geometry optimization worked with the historical solver.** This experiment varied three element lengths and two gaps of the [free-space Yagi](../tests/fixtures/free/yagi.nec). All wires retained their orientation, 21 segments, 1 mm radius and connectivity. A 1 V source drove the centre of the second element at 299.792458 MHz.

Both dev7 and dev8 wheels reproduced the [recorded gradients, final geometry and Fortran comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/gradient_check.json). The [optimization review](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/review-tensors.md) measures step time and peak memory on existing antennas and explains why field projection must use the same geometry as the solve.

The [test program](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/gradient_check.py) constructs the plan with [`wire_plan(parse_program(deck))`](backend.md#use-a-wire-calculation-in-pytorch), passes float64 endpoints to `Plan.geometry`, calls `Plan.solve` and projects the complex far field. It uses the same legacy integration and KH decisions as the compatibility path. Its scalar objective is realized gain toward +x for a 50 Ω source, computed as power gain times `1 − |(Z − 50)/(Z + 50)|²`. The tensor calculation retains the derivative through endpoints, basis, matrix, solve, currents, power and field. The public text-deck path returns read-only host arrays.

At the initial geometry all five PyTorch derivatives were checked by perturbing the input deck and rerunning the full unrounded API. The worst relative error was 1.81 × 10⁻⁷ at a 10 µm step and 5.41 × 10⁻⁸ at 3 µm.

A bounded PyTorch L-BFGS trial with a strong Wolfe line search took 22 objective evaluations. Each length could move by up to 45 mm. Both gaps were constrained to 0.1–0.3 m. The independent 1981 executable received the starting and final geometries in fixed columns. The two programs used the same rounded deck bytes for that comparison.

| Measurement | Initial | Final |
| --- | ---: | ---: |
| Three lengths, m | 0.520, 0.490, 0.450 | 0.478589, 0.456381, 0.449937 |
| Two gaps, m | 0.200, 0.200 | 0.283087, 0.249247 |
| 1981 feed impedance, Ω | 30.4322 + j48.6322 | 30.4080 + j2.81144 |
| 1981 printed power gain, dBi | 8.57 | 9.30 |
| Realized gain from printed 1981 values, dBi | 6.952 | 9.029 |
| Unrounded package realized gain, dBi | 6.955 | 9.032 |

The small difference between the final two rows includes the printed gain's 0.01 dB precision. Both paths show a gain improvement of about 2.08 dB. This is one local, single-frequency design result. The [earlier bandwidth and mesh study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/gradients.md) illustrates why a final design also needs held-out frequencies, discretization and fabrication checks.

For `antsolve.design.solve`, pass `ground=Soil(...)` and `ground_model="sommerfeld"` to optimize the wire geometry at fixed frequencies. Use `ground_model="reflection"` (the default) for a frequency derivative. Keep the ground calculation fixed when checking slopes.

The [Sommerfeld wire tests](../tests/test_ground_kernel.py) also compare resistance derivatives for a height change and a radius change against central differences. Those tests keep the frequency, connections, quadrature choices and interpolation branches fixed. The table generator does not carry soil derivatives. No optimizer or derivative interface for arbitrary mixed decks is part of the package.

An optimizer must keep connected endpoints coincident and respect ground contacts. Changes to the segment count, feed ordinal or wire connections require a new discrete calculation. Even with fixed connections a historical approximation switch or adaptive integration decision can make a local derivative unreliable. Check finite differences near those boundaries. The optimizer here is only a developer check and is excluded from the wheel.

```sh
python -m unittest tests.test_backend_gradients tests.test_solver_optimization
```
## Fixed-topology input checks

Pass changes through `plan.geometry(starts=…, ends=…, radii=…, frequency_hz=…)`. Coordinates have shape `(..., W, 3)` and radii `(..., W)` in metres, with one row per resolved wire span. Leading batch dimensions must broadcast. Both `frequency_hz` and the original `frequency` keyword take Hz. `Model.f` takes MHz.

In eager execution the plan rejects invalid dimensions, nonfinite values, nonpositive lengths, radii or frequencies, separated junctions, new contacts at segment nodes, changed ground connections and changed EK endpoint decisions. Use the same tensor for shared endpoints. With `GN 0`, an endpoint on the ground plane needs the image connection from `GE 1`. Rebuild a plan when contact changes. A topology change requires a newly resolved model and plan. The ordinary deck path trusts the interpreted geometry, so pass explicit overrides instead of editing plan tensors in place. These checks leave the gradient graph intact. A traced graph can freeze Python decisions, so check new inputs in eager mode before reusing a trace.

### Symmetric wires and distributed loading

The NEC-2 `LOAD` routine calculates the impedance for one symmetric cell and copies it to the others. With `GX` or `GR`, use the **same differentiable length parameter** for corresponding segments carrying `LD 2`, `LD 3` or `LD 5`. Also tie the radius for `LD 5`. The plan checks equal loaded dimensions across copies within a relative tolerance of 10⁻⁹. A value check cannot establish that two equal numbers came from the same variable. For independent derivatives, expand the copies to separate `GW` records with the intended loads and reparse.

The [test](../tests/test_plan_domain.py) compares two loaded dipoles expressed first as a reflected pair, then as explicit wires. The tied length derivative and feed impedance agree. If only one 0.5 m dipole is lengthened to 0.6 m, the required distributed load of 1,000 Ω/m changes from 45.45 to 54.55 Ω per segment. A plan still copying the first cell would leave the second at 45.45 Ω. The check rejects this change.

### Segment and observation axes

Use distinct leading axes for a Cartesian product. With three geometries and two frequencies, vary one endpoint with shape `(3, 1, W, 3)` and supply `frequency_hz` with shape `(2,)`. The solution has batch shape `(3, 2)`. A common length-two axis on *both* arguments pairs inputs elementwise. The [ground tests](../tests/test_ground_batches.py) compare full batches with individual solves, including the easily missed square two-by-two case. `GN 2` uses a fixed-frequency Sommerfeld grid.

The same test file compares one batched calculation against 24 individual solutions over lossy ground. It varies two sets of loads, two drives, three wire geometries and two frequencies. The derivatives of a weighted sum of complex currents and both field components agree for all eight inputs, including the two angle tensors. This checks that independent designs stay separate and a parameter shared between them receives the sum of their contributions.

* Explicit drives and load overrides use shape `(..., plan.n)`. Zero unexcited entries. For several independent drive sets, stack complete segment vectors. The [batched checks](../tests/test_backend_gradients.py) compare two drives and three loads to individual solves and differentiate through both inputs.
* For `plan.field` the angles are in radians. Scalar directions keep the final observation axis. With `B` frequencies and one direction each field component has shape `(B, 1)`. Leading dimensions of angle batches broadcast with the solutions. Flatten an independent two-dimensional angular grid into pairs before evaluating it across a batch.
* Line charge uses a frequency in Hz per solution. The [near-field projection](../antsolve/kernels/near.py) takes an array of Cartesian points for a single geometry and one solution. For a sweep, call it separately for each solution or request `NE` or `NH` on the input deck.

### Differentiate a dipole at two frequencies

Here is a small design check without an optimization library. The three candidate lengths have one frequency axis of size one. The two frequencies broadcast over those lengths. The feed remains at the midpoint and the mesh stays fixed. At each length compute the mean reflected power fraction relative to 50 Ω. Summing the three independent objectives gives one reverse pass with a derivative for each length.

```python
import torch
from antsolve import parse_program
from antsolve.compat import wire_plan

deck = """CE Horizontal dipole over lossy ground
GW 1 11 -.25 0 .30 .25 0 .30 .001
GE 1
GN 0 0 0 0 13 .005
EX 0 1 6 0 1
XQ
EN
"""
plan = wire_plan(parse_program(deck))
length = torch.tensor([.46, .48, .50], dtype=torch.float64, requires_grad=True)
axis = plan.starts.new_tensor([1., 0., 0.])
mid = (plan.starts + plan.ends) / 2
offset = length[:, None, None, None] * axis / 2
g = plan.geometry(starts=mid - offset, ends=mid + offset, frequency_hz=[290e6, 300e6])
_, _, _, (a, b, c) = plan.solve(g)
z = plan.voltage[plan.feeds[0]] / (a + c)[..., plan.feeds[0]]
reflected = abs((z - 50) / (z + 50)) ** 2
slope, = torch.autograd.grad(reflected.mean(dim=1).sum(), length)
print(z.shape, slope.tolist())
```

Each row in `z` represents one length, with columns at 290 and 300 MHz. The derivatives are approximately −6.08559, +1.67346 and +6.43327 per metre. A short increase in the 0.46 m dipole length reduces the objective in this example. The [test](../tests/test_ground_batches.py) checks each slope against a central difference of separately parsed decks. A changed contact, mesh or electrical setting needs its own validation.
