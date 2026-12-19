# Can an optimizer trust the slope?

Slide a wire lengthwise beside a driven wire. The gap stays at 10 mm. At an offset of 700 mm the installed Galerkin solver predicts that another millimetre of travel **increases** reactance by 0.445 Ω. Independent integration predicts a **decrease** of 0.0245 Ω. The hybrid calculation recovers the decrease and removes a false turning point near 736 mm.

![Reactance and its derivative as one wire slides. The installed rule gives a peak near 736 mm. The hybrid curve decreases steadily through all six independent checks.](offset.png)

Both wires are 14 m long with 1 mm radius, seven equal segments and a 7.1 MHz excitation on the fourth segment of the first wire. A source endpoint projects into the interior of a receiving segment. The field there varies on the scale of the gap. A rule concentrated at the receiver ends can miss it. PyTorch can accurately differentiate that inaccurate answer. [Sweep](evidence/offset.csv) · [Independent samples](evidence/ports.csv) · [Figure source](figure.py)

For bends and tilted wires, the [comparison of five near-field integrals](lines.md) checks the supplied independent references, derives a version that needs only one source moment, and measures the cost of the gradients.

## Use the candidate

This study runs from a checkout. It keeps the existing Galerkin current representation, junction treatment, sources, mesh and measurements. Neither installed solver selects the new integration rule.

~~~python
import torch
from experiments.integration.models import offset_pair
from experiments.integration.study import Study

offset_mm = torch.tensor(700.0, dtype=torch.float64, requires_grad=True)
z = offset_pair(Study(), offset_mm)
slope, = torch.autograd.grad(z.imag, offset_mm)
print(z.item(), slope.item())  # 3.922354 - 316.990469j, -0.02449543
~~~

Use `Study().solve(...)` on a Python design or `Study().simulate(...)` on a deck. The study covers the ordinary reduced wire kernel in free space and over perfect ground. It excludes finite ground, `EK`, explicit `KH` and saved systems. It targets first derivatives. An exact relative tilt derivative at parallelism does not imply a correct angular Hessian there.

[The derivation](derivation.md) gives the endpoint formulas and the rule selection criteria. [The dispatcher](pairs.py) works on each segment pair.

* **Nearby parallel wires** use four endpoint combinations for all nine entries, including the self term. A separate first variation accounts for relative tilt. In the example above, rotating the second wire about its center gives a slope of 5.18483 Ω per milliradian at exact alignment.
* **Bends, near crossings and short feeds** use analytical source potentials with all endpoint charges. Only the shorter interval needs sampled integration. It gets extra resolution around projected ends and the closest approach of the lines.
* **Distant pairs** use low-order Gauss integration of the smooth field. This avoids large-argument series and subtracting nearly equal endpoint values. Long segments are partitioned internally for integration and projected back to the original basis.

## Try another integral

The [reference kit](reference.md) runs in NumPy independently of the solver. It includes a [fixed tilt check](wire_reference.json) and an extended-precision generator for 33 geometries. One check integrates the dyadic field directly. Another integrates by parts and keeps the endpoint charges.

* In the [12 tilt checks](evidence/tilt.csv), the largest absolute errors were $9.1\times10^{-13}$ in a dimensionless entry and $4.8\times10^{-11}$ in a derivative per radian.
* The [full Jacobian check](evidence/derivatives.csv) covers translation, both tangents, both half lengths and radius. It includes both sides of each distance threshold. The largest scaled derivative discrepancy was $9.53\times10^{-12}$. Each derivative is scaled by its largest reference magnitude, with a floor of one.
* A [separate test](../../tests/test_galerkin_integration.py) rotates four joints in 3D before reintegrating them in extended precision. All scaled differences are below $10^{-9}$. Recovering the displacement between the endpoints accurately matters here because the slope near contact is sensitive to tiny changes in displacement.

To compare another PyTorch rule under the same antenna solver, supply a function with the signature of [`integrate`](pairs.py). The inputs are three real arrays of shape `(pairs, 3)` for the displacement and tangents and three of shape `(pairs,)` for the half lengths and receiver radius. Return an ordered complex128 array of shape `(pairs, 3, 3)`. The rule must respect transpose symmetry at a common radius.

~~~python
from functools import partial
from experiments.integration.score_wire import print_scores
from experiments.integration.study import Study, hybrid
from experiments.integration.validate import evaluate
from candidate import integrate

print_scores(partial(evaluate, rule=integrate))
solver = Study(partial(hybrid, rule=integrate))
~~~

## How much changes at the feed?

[The independent calculation](ports.py) reuses the same geometry and trial coefficients. It reintegrates every pair using extended-precision NumPy quadrature, projects the matrix in extended precision and solves in complex128. The table shows absolute complex impedance differences in ohms. All doublets have two 10 m arms, a physical two-wire feeder and a single driven bridge.

| Free-space control at 7.1 MHz | Installed Galerkin | Hybrid |
|---|---:|---:|
| Parallel pair at 700 mm offset | 1.20 | 2.0 × 10⁻¹⁰ |
| Parallel pair at 800 mm offset | 9.81 | 2.0 × 10⁻¹⁰ |
| 50 mm feeder, 7 + 7 cuts | 5.6 × 10⁻⁹ | 2.6 × 10⁻⁹ |
| 50 mm feeder, 7 + 8 cuts | 0.00431 | 1.5 × 10⁻⁹ |
| 10 mm feeder, 7 + 8 cuts | 0.0776 | 1.5 × 10⁻⁹ |
| Routed 100 mm feeder, 9 + 9 vertical cuts | 1.28 × 10⁻⁶ | 1.3 × 10⁻⁹ |
| Routed 100 mm feeder, 9 + 10 vertical cuts | 9.67 × 10⁻⁷ | 1.9 × 10⁻⁹ |

[The full results](evidence/ports.csv) include seven offsets, five tilts and five doublets. The zero tilt repeats the 700 mm geometry with a different derivative. Changing the reference quadrature from order 12 to 20 moved impedance by at most $7.6\times10^{-11}$ Ω. Independent slopes use centered differences at three step sizes and fourth-order extrapolation. The file includes the change between extrapolations. Small differences near the numerical floor do not rank the methods reliably.

### Check existing decks

[The deck comparison](evidence/decks.csv) ran 101 actions in all 62 applicable programs from the [existing audit](../solvers/coverage.md), including 31 public examples. It excludes programs without wires, programs with unsupported kernel or ground settings and saves or restores. It checks report structure, then compares currents and impedances after halving each integration interval on both axes and disabling the endpoint shortcut. The trial functions and unknowns stay fixed. This tests numerical consistency, with some formulas shared by both runs.

On 61 programs the largest impedance change was below $3\times10^{-9}$ Ω. [TEST299](../../compatibility/models/free/test299.nec) moved by $1.39\times10^{-7}$ Ω. This single uniform wire above a perfect plane admits a separate check with only one integral per separation for the wire and its image. [Extended-precision projection](evidence/test299.csv) puts the hybrid answer within $7.1\times10^{-9}$ Ω and the refined answer within $1.33\times10^{-7}$ Ω. Rounding the same reference integrals before projecting onto the trial functions changes impedance by $7.6\times10^{-8}$ Ω. On this mesh, large adjacent charge terms cancel, so finer quadrature alone is a poor accuracy reference.

### Can we avoid subtracting two large charges?

At a shared endpoint, the charge on one piece of wire nearly cancels the charge on its neighbor. [A separate experiment](contacts.py) sums those charges before multiplying by the large field at the joint. It retains the charge left over at every node, including both open ends. [The algebra](derivation.md#summing-charges-at-a-joint) applies to a straight wire with a common radius.

| TEST299, 299 segments | Difference from extended-precision impedance | Assembly and solve |
|---|---:|---:|
| Hybrid with quadrature on short spans | 7.0 × 10⁻⁹ Ω | 288 ms |
| Force the analytical formula on self and adjacent pairs | 1.02 × 10⁻⁷ Ω | 172 ms |
| Same formula with charges summed at each node | 5.7 × 10⁻⁹ Ω | 184 ms |

[Five timed evaluations](evidence/contacts.csv) follow a warmup with geometry and trial functions already built. On an ordinary [21-segment dipole](../../benchmarks/models/half.nec), all three agree within $10^{-11}$ Ω and take about 3 ms. The hybrid still uses quadrature on very short spans. Extending the separate calculation to general junctions requires preserving every source and radius convention.

### Where would an arbitrary-angle formula help?

Try tilting the parasitic wire by 0.5 mrad. Of 105 segment pairs, 19 now need one-dimensional quadrature for nearby nonparallel wires. Those 19 pairs take 161 receiver panels. The routed doublet uses that rule for 16 pairs and the 14-element Yagi never needs it. The tilt and bend examples exercise an arbitrary-angle method directly.

[Counting actual evaluations](evidence/usage.csv) across the 62 decks gives 678,279 pairs. There are 165 close nonparallel pairs in ten decks, including 60 on [KC2MK’s two triangular loops](../../compatibility/models/free/funet-delta.nec). The remaining one-dimensional quadratures are 597 short parallel pairs, all on TEST299. The counts include image interactions, different receiver radii and integration subdivisions where applicable. Each panel takes 14 evaluations of the source potentials, with two extra evaluations per pair for the endpoints. A small number of expensive interactions can still dominate runtime.

## What does the analytical part buy?

The **graded** control uses the same treatment of distant pairs, symmetry and batching as the hybrid. It evaluates nearby parallel pairs with the same graded receiver quadrature used at bends. The hybrid replaces those integrals with the analytical endpoint formula where well conditioned.

| Objective and all first derivatives | Installed | Graded | Hybrid | Installed / hybrid peak MiB |
|---|---:|---:|---:|---:|
| Offset pair, 1 variable | 36 ms | 41 ms | 12 ms | 327 / 279 |
| Tilted pair, 1 variable | 39 ms | 43 ms | 27 ms | 327 / 289 |
| Staggered 50 mm feeder, 3 variables | 110 ms | 76 ms | 25 ms | 422 / 287 |
| Staggered 10 mm feeder, 3 variables | 119 ms | 69 ms | 25 ms | 421 / 287 |
| Routed feeder, 3 variables | 233 ms | 103 ms | 36 ms | 594 / 302 |
| 14-element Yagi, 26 variables, 3 frequencies | 6,390 ms | 1,253 ms | 866 ms | 9,054 / 862 |

At 700 mm offset the **slope needs a separate accuracy check**. At receiver order 192 the installed rule gets reactance within a milliohm, yet the slope is still off by 8.6%. The table compares each result to the same [independent values](evidence/ports.csv).

| Receiver rule | Absolute error in reactance (Ω) | Absolute error in slope (Ω/mm) | Time with gradient |
|---|---:|---:|---:|
| Installed, order 12 | 1.20 | 0.469 | 36 ms |
| Order 128 | 0.0381 | 0.00735 | 366 ms |
| Order 192 | 0.000602 | 0.00212 | 456 ms |
| Order 256 | 0.000223 | 1.31 × 10⁻⁵ | 627 ms |
| Order 512 | 9.42 × 10⁻⁹ | 8.36 × 10⁻⁹ | 1,019 ms |
| Hybrid | 2.02 × 10⁻¹⁰ | 1.21 × 10⁻¹² | 12 ms |

At absolute tolerances of $10^{-7}$ Ω for complex impedance and $10^{-7}$ Ω/mm for slope, both order 512 and the hybrid passed. The hybrid took about 1/82 of the time. These orders are samples, so the table does not establish the minimum acceptable order.

[Raw runs](evidence/time.jsonl) include forward-only measurements. These are median CPU times over five evaluations after one warmup, one process per setting, on one performance core of an Intel Core Ultra 5 125H with PyTorch 2.13.0+cpu, float64 and complex128. Peak RSS includes imports and warmup. All three Yagi frequencies share a single reverse pass.

## From a gradient to a cut list

[The Yagi check](yagi.py) uses the [existing 14-element example](../../examples/yagi_rejection.py) with 19 segments per element. All 26 starting gradients agree with extrapolated finite differences to within $1.5\times10^{-8}$ relative. The optimization took 49 objective and gradient evaluations. At the three design frequencies minimum forward-to-rear rejection improved from 18.81 to 29.78 dB. Rounding dimensions to millimetres gave 28.83 dB.

[The rounded deck](evidence/rounded.nec) uses 23 segments per element. A separate sweep covers 430–440 MHz in 0.25 MHz steps and rear azimuths from 90° to 270° in 1° steps.

| Rounded design, 41 frequencies | Minimum rejection | Minimum realized forward gain | Maximum SWR at 50 Ω |
|---|---:|---:|---:|
| [Hybrid Galerkin](evidence/yagi.json) | 28.51 dB | 16.34 dBi | 1.32 |
| [Fortran NEC2DX](evidence/fortran.csv) | 28.51 dB | 16.46 dBi | 1.37 |

The installed and hybrid Galerkin calculations differ by at most $4.5\times10^{-8}$ dB on the 7,421 rejection samples. Fortran tests a different formulation on the same metal. Its output does not serve as a reference for the Galerkin integral.

## What remains unresolved

**The passive bends still appear to produce power.** On the aligned 25-segment doublet, both Galerkin rules give 60.78 µW leaving a passive cube around the upper bends, out of 178.84 µW supplied at the feed. Both balance total radiated and accepted power within 1 pW. [Two flux orders](evidence/power.csv) reproduce the [earlier local discrepancy](../galerkin/flux.md). Resolving the integral separates this physical modeling problem from the false turning point above.

Before changing the installed solver, test the remaining ground and kernel paths and review saved factor compatibility. The [arbitrary-angle comparison](lines.md) recommends the weak form with analytical edges and explicit first derivatives. The threshold tests here provide empirical checks. They do not guarantee a particular error for every mesh.

## Reproduce

Run from the checkout root in the PyTorch environment. The tests include both automatic differentiation modes, independent radii, the perfect-ground image and rejection of saved systems. The full derivative and antenna references require at least 64 significand bits in NumPy long double.

~~~sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest tests.test_galerkin_integration
python -m experiments.integration.validate --tilt
python -m experiments.integration.validate
python -m experiments.integration.ports
python -m experiments.integration.decks
python -m experiments.integration.decks --test299
python -m experiments.integration.contacts
python -m experiments.integration.usage
python -m experiments.integration.power
python -m experiments.integration.yagi
python -m experiments.integration.benchmark offset tilted staggered tight routed yagi --repeat 5
~~~

These commands write measurements to standard output. The benchmark's installed Yagi gradient can consume more than 12 GiB. Omit `yagi` from that command on smaller hosts. The recorded benchmark used `taskset -c 4` on Linux. For the optional Fortran check run `python -m experiments.integration.fortran .build/reference` with the [local reference build](../../compatibility/fortran/README.md). To redraw the plot, run `python -m experiments.integration.figure --measure` using PyTorch, then `python -m experiments.integration.figure` with Matplotlib. The two steps regenerate the recorded sweep and PNG.
