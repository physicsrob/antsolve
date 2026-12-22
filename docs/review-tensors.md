# Geometry optimization and PyTorch performance

**Keep the eager PyTorch wire solver as the default.** The existing plan supports useful geometry gradients. The first performance question for these designs is how much of the matrix calculation to save for differentiation. A compiled extension can wait for a workload that needs it.

## What a designer can rely on

1. Create a [wire plan](../antsolve/system.py) from a parsed, voltage-driven wire action. Share a design variable across every occurrence of the same physical endpoint. Rebuild [geometry and currents](../antsolve/kernels/wire.py) in each objective evaluation. A retained factorization is useful for multiple drives on one structure. After a geometry change, its matrix and derivatives are stale.
2. Keep [domain checks](../antsolve/kernels/domain.py) active. Changing contacts, mesh, feed ordinals or EK end choices requires a new plan. Use [separate axes](gradients.md#segment-and-observation-axes) for independent designs and frequencies. A negative conductivity field is [converted at setup](ground-lifetime.md#negative-conductivity-field). A frequency override on the resulting plan retains that conductivity. Reissuing the negative field in a new job can describe different soil. GN 2 requires a separate fixed-frequency plan.
3. Keep optimization losses in float64 tensors through the reverse pass. Check perturbed designs with the ordinary deck API, especially near a change in integration rule, ground branch or KH approximation. Check mesh and frequency sensitivity before trusting a design. Reject nonpositive input power when ranking passive antennas. The [Yagi example](gradients.md) and [multifrequency tests](../tests/test_ground_batches.py) cover concrete objectives. Network, mixed-surface and saved-system actions remain outside this gradient interface.

### Keep currents with their geometry

A shape check cannot tell two 63-segment designs apart. With the [existing Yagi parameters](../compatibility/gradient_check.py), projecting the tuned currents onto the initial geometry silently changes the realized gain towards +x from 9.032 to 6.345 dBi. Both values look plausible.

Keep the solve and projection together in one objective today. If optimization becomes a public workflow, consider a tensor result that binds the geometry, actual drive and coefficients and projects its own fields. Keep the low-level functions for callers who need to manipulate individual tensors.

```python
from compatibility.gradient_check import INITIAL, TUNED, deck
from antsolve import parse_program
from antsolve.compat import wire_plan

plan = wire_plan(parse_program(deck(INITIAL)))
tuned = wire_plan(parse_program(deck(TUNED)))
g = plan.geometry(starts=tuned.starts, ends=tuned.ends)
abc = plan.solve(g)[-1]
theta = 90 * plan.profile.radians_per_degree
et, ep = plan.field(g, abc, theta, 0)  # Eθ times range ≈ −2.882 + 0.144j V
# Substituting plan.geometry() here gives −1.870 + 0.995j V for the same currents.
```

## A measured design step

The [offline experiment](../compatibility/review_tensors.py) differentiates the reflected power fraction at a 50 Ω source, `|(Z − 50)/(Z + 50)|²`. It evaluates one step at the original geometry. A scalar displacement moves both ends outwards along the element axis, leaving zero coordinates fixed. The NBS example ties all folded-driver contacts. The slope is per metre of displacement, so an isolated dipole's total length changes by twice the displacement.

| Existing input | Segments | Assemble, ms | Dense solve, ms | Backward, ms | Entire step, ms | Slope, m⁻¹ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Three-element Yagi](../benchmarks/models/yagi.nec) | 63 | 10.54 | 0.19 | 14.24 | 26.23 | 53.11236 |
| [NBS six-element Yagi](../benchmarks/nbs/free/yagi_06.nec) | 149 | 32.61 | 0.54 | 39.57 | 75.25 | 36.46516 |
| [Horizontal dipole, GN 0](../benchmarks/models/horizontal_g0.nec) | 41 | 8.64 | 0.16 | 13.75 | 23.69 | −0.49645 |
| [Horizontal dipole, GN 2](../benchmarks/models/horizontal_g2.nec) | 41 | 18.75 | 0.15 | 22.74 | 43.00 | −0.48019 |

Each slope agreed with a central difference of two independently reparsed decks at ±10 µm within 1.1 × 10⁻⁶ relative error. The forward dense solve took less than 1% of a step in each case. The backward column includes differentiation through every operation, including the solve. Larger matrices or large observation grids can give a different balance.

### Trade time for memory when necessary

The standard 64-row assembly loop bounds the size of one block. Autograd can still retain intermediate tensors across *all* blocks. In the alternative calculation, PyTorch activation checkpointing recomputed each [matrix block](../antsolve/kernels/wire.py) during the reverse pass. The objective and slope stayed identical on this CPU.

| Case | Ordinary saved MiB | Checkpointed saved MiB | Checkpointed step, ms |
| --- | ---: | ---: | ---: |
| Three-element Yagi | 13.49 | 0.15 | 45.39 |
| NBS six-element Yagi | 49.45 | 0.75 | 111.92 |
| Horizontal dipole, GN 0 | 8.32 | 0.07 | 45.14 |
| Horizontal dipole, GN 2 | 17.31 | 0.07 | 80.48 |

Saved MiB counts distinct storage still visible through PyTorch saved-tensor hooks immediately before backward. It excludes objects retained outside the hooks and temporary workspace.

### Peak process memory

The [12 Linux measurements](../compatibility/acceptance/evidence/dev7/peak.jsonl) show why saved storage alone can mislead. For each entry below, take the median peak resident set size of three fresh processes. Each process ran three full forward and backward steps with one numerical thread. The peak includes the interpreter, PyTorch and any overhead of checkpointing.

| Existing NBS Yagi | Segments | Ordinary, MiB | Checkpointed, MiB |
| --- | ---: | ---: | ---: |
| [Six elements](../benchmarks/nbs/free/yagi_06.nec) | 149 | 335 | 348 |
| [Seventeen elements](../benchmarks/nbs/free/yagi_17.nec) | 380 | 705 | 417 |

Both modes gave identical objective values and slopes for each antenna. On the larger array the slope was 12.070573 m⁻¹. Rewriting the deck at ±3 µm gave 12.070565 m⁻¹. The larger case saved 41% of peak memory. The smaller case consumed slightly more. Limit the number of simultaneous designs first and measure peak memory at the intended problem size before choosing recomputation. This experiment uses unloaded wires and ships outside the package.

### When an extension would help

For a throughput problem, profile [interaction fields](../antsolve/kernels/electric.py) and [adaptive quadrature](../antsolve/kernels/quadrature.py) inside assembly before choosing a kernel. The [earlier native experiment](../research/performance.md#a-matched-compatibility-benchmark) covered a narrower workload. A future implementation should preserve double precision and historical branch choices, support reverse derivatives, and beat the full warm design step at matching accuracy. Keep PyTorch's dense solve and the existing compatibility checks.

## Reproduce

```sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m compatibility.review_tensors --repeats 7
```

Intel Core Ultra 5 125H, PyTorch 2.13.0+cpu, one thread. The [recorded timing results](../compatibility/acceptance/evidence/dev7/timing.json) used the solver from dev6. Each figure is the median of seven runs after one warm-up of each method, alternating order. The entire step includes geometry checks, basis, assembly, solve, current projection, objective and backward. Parsing, initial grid generation, field grids, printing and optimizer bookkeeping are excluded. Storage probes run separately. A second run reproduced all four slopes and storage counts. The NBS step varied from 75 to 112 ms across runs on this shared host. Treat the times as local observations.

For the Linux memory check, run the following from the checkout. Each invocation prints the deck name, mode, peak in MiB, objective and slope.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for trial in 1 2 3; do
  for antenna in 06 17; do
    for mode in ordinary checkpoint; do
      python - "$antenna" "$mode" <<'PY'
from pathlib import Path
from resource import getrusage, RUSAGE_SELF
import sys
from antsolve import parse_program
from antsolve.compat import wire_plan
from compatibility.review_tensors import _step

deck = Path("benchmarks/nbs/free") / f"yagi_{sys.argv[1]}.nec"
plan = wire_plan(parse_program(deck.read_bytes()))
mode = sys.argv[2]
steps = [_step(plan, 1, mode == "checkpoint")[:2] for _ in range(3)]
assert steps[0] == steps[1] == steps[2]
print(deck.name, mode, getrusage(RUSAGE_SELF).ru_maxrss / 1024, *steps[0])
PY
    done
  done
done
```
