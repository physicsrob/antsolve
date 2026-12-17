# Geometry optimization check

**Continuous geometry optimization worked with the historical solver.** This experiment varied three element lengths and two gaps of the [free-space Yagi](../benchmarks/models/yagi.nec). All wires retained their orientation, 21 segments, 1 mm radius and connectivity. A 1 V source drove the centre of the second element at 299.792458 MHz.

The [test program](../compatibility/gradient_check.py) constructs the plan with [`wire_plan(parse_program(deck))`](backend.md#use-a-wire-calculation-in-pytorch), passes float64 endpoints to `Plan.geometry`, calls `Plan.solve` and projects the complex far field. It uses the same legacy integration and KH decisions as the compatibility path. Its scalar objective is realized gain toward +x for a 50 Ω source, computed as power gain times `1 − |(Z − 50)/(Z + 50)|²`. The tensor calculation retains the derivative through endpoints, basis, matrix, solve, currents, power and field. The public text-deck path returns read-only host arrays.

At the initial geometry all five PyTorch derivatives were checked by perturbing the input deck and rerunning the full unrounded API. The worst relative error was 1.81 × 10⁻⁷ at a 10 µm step and 5.41 × 10⁻⁸ at 3 µm. See the [values and sensitivities](../compatibility/acceptance/evidence/phase3/gradient_check.json).

A bounded PyTorch L-BFGS trial with a strong Wolfe line search took 22 objective evaluations. Each length could move by up to 45 mm. Both gaps were constrained to 0.1–0.3 m. The independent 1981 executable received the starting and final geometries in fixed columns. The two programs used the same rounded deck bytes for that comparison.

| Measurement | Initial | Final |
| --- | ---: | ---: |
| Three lengths, m | 0.520, 0.490, 0.450 | 0.478589, 0.456381, 0.449937 |
| Two gaps, m | 0.200, 0.200 | 0.283087, 0.249247 |
| 1981 feed impedance, Ω | 30.4322 + j48.6322 | 30.4080 + j2.81144 |
| 1981 printed power gain, dBi | 8.57 | 9.30 |
| Realized gain from printed 1981 values, dBi | 6.952 | 9.029 |
| Unrounded package realized gain, dBi | 6.955 | 9.032 |

The small difference between the final two rows includes the printed gain's 0.01 dB precision. Both paths show a gain improvement of about 2.08 dB. This is one local, single-frequency design result. The [earlier bandwidth and mesh study](../research/gradients.md) illustrates why a final design also needs held-out frequencies, discretization and fabrication checks.

The [Sommerfeld wire tests](../tests/test_ground_kernel.py) also compare resistance derivatives for a height change and a radius change against central differences. Those tests keep the frequency, connections, quadrature choices and interpolation branches fixed. The table generator does not carry soil derivatives. No optimizer or derivative interface for arbitrary mixed decks is part of the package.

An optimizer must keep connected endpoints coincident and respect ground contacts. Changes to the segment count, feed ordinal or wire connections require a new discrete calculation. Even with fixed connections a historical approximation switch or adaptive integration decision can make a local derivative unreliable. Check finite differences near those boundaries. The optimizer here is only a developer check and is excluded from the wheel.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
.venv/bin/python -m compatibility.gradient_check
.venv/bin/python -m compatibility.gradient_check --printed .build/printed
```

The second command additionally requires the [reconstructed build](../compatibility/printed/README.md) and invokes it only on the two generated Yagi decks.

## Fixed-topology input checks

Pass changes through `plan.geometry(starts=…, ends=…, radii=…, frequency_hz=…)`. Coordinates have shape `(..., W, 3)` and radii `(..., W)` in metres, with one row per resolved wire span. Leading batch dimensions must broadcast. Both `frequency_hz` and the original `frequency` keyword take Hz. `Model.f` takes MHz.

In eager execution the plan rejects invalid dimensions, nonfinite values, nonpositive lengths, radii or frequencies, separated junctions, new contacts at segment nodes, changed ground connections and changed EK endpoint decisions. Use the same tensor for shared endpoints. A topology change requires a newly resolved model and plan. The ordinary deck path trusts the interpreted geometry, so pass explicit overrides instead of editing plan tensors in place. These checks leave the gradient graph intact. A traced graph can freeze Python decisions, so check new inputs in eager mode before reusing a trace.
