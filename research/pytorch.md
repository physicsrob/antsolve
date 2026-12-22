# Can PyTorch be the backend?

**Yes. I would start with a single PyTorch solver, with a small optional CPU extension for matrix assembly.** Keep the wire geometry, basis, loading, dense linear algebra, physical currents, port responses, pattern calculations and design objectives in ordinary PyTorch. Give the legacy card reader and report renderer their own code. The existing NumPy implementation is a useful check during development.

See [the workload comparison with PyNEC](speed.md) for every supported core case, one- and four-thread measurements, native FR sweeps and the cost of launching a process for one deck. The sections below focus on how the operator fits into the solver.

The first timing experiment compared an eager tensor expression with a C++ loop. It showed that assembly needed attention. It did not test the cost of including that loop in PyTorch. The follow-up ran the same compiled code through both interfaces. On the irregular 1,024-segment problem, with four assembly workers and a single solver thread, the whole-job medians differed by 1.5 ms out of about 95 ms. In the [clean replay](replay.md), PyTorch took 107.4 ms and the direct implementation took 98.2 ms, a larger 9% gap. Both runs support keeping one solver. They leave room for measurable differences in overhead and linear algebra.

## Run it

From the research workspace, build the small extension with `make .build/fused.so`. The following example reads a real deck, computes input impedance, and differentiates reflected power fraction with respect to total wire length in metres. `cpu_plan(model, accelerate=False)` uses ordinary CPU tensors and requires no compiled NEC library. Both versions use PyTorch and NumPy, the latter for host metadata and quadrature constants. No PyNEC installation or reference array is used in this calculation.

```python
import torch
from experiments.reference.deck import parse
from experiments.reference.models import MODELS
from experiments.tensor.torch_op import cpu_plan

model = parse((MODELS / "half.nec").read_text(), "free")
p = cpu_plan(model, workers=1)
length = torch.tensor(0.5, dtype=torch.float64, requires_grad=True)
g = p.geometry(starts=p.starts * (length / 0.5), ends=p.ends * (length / 0.5))
matrix, rhs, coefficients, (a, b, c) = p.solve(g, order="legacy")
current = a + c
i = p.feeds[0]
z = p.voltage[i] / current[i]
reflected = abs((z - 50) / (z + 50)) ** 2
slope, = torch.autograd.grad(reflected, length)
print(z.item(), slope.item())
```

On this input the printed values are 84.82037 + 48.02248j Ω and a slope of +8.00878 per metre for the reflected power fraction. The slope describes a local perturbation with the segment count held fixed.

For report output pass `plan_factory=cpu_plan` to [render](../experiments/reference/listing.py). This shares the formatting code with the existing pipeline. Tensors move to host arrays at the output boundary. The tensor API keeps its computational graph. Reading a printed value back cannot restore that graph.

### Reuse the same geometry for a sweep of feed phases

This second example uses the same imports. It solves two independent source columns in one call and combines them for 361 voltage pairs. It computes the complex fields only twice at the specified direction. The gain normalization still uses the accepted power of each combination.

```python
from experiments.tensor.responses import Responses

m = parse((MODELS / "phased.nec").read_text(), "free")
ports = Responses(cpu_plan(m))
look = ports.observe([torch.pi / 2], [0.0])
phase = torch.linspace(-torch.pi, torch.pi, 361, dtype=torch.float64)
drive = torch.stack((torch.ones_like(phase), torch.exp(1j * phase)), dim=-1)
answer = ports.solve(drive)
e_theta, e_phi, dbi = look(answer)
best = dbi[:, 0].argmax()
print(torch.rad2deg(phase[best]).item(), dbi[best, 0].item())
```

The sampled maximum is 6.310 dBi at −147°. Both equal-amplitude drives remain active. This is a one-degree grid search with no interpolation.

The [prepared response implementation](../experiments/tensor/responses.py) stores current and admittance columns and creates additional observation columns on demand. A changed wire, ground, load on a wire, or frequency requires preparing new responses. A reciprocal circuit between existing terminals can change without a new electromagnetic solve. Explicit response objects keep these lifetimes visible to the caller.

## The operator boundary

The [extension registration](../experiments/tensor/torch_op.py) uses [PyTorch custom operators](https://docs.pytorch.org/tutorials/advanced/python_custom_ops.html). `antsolve::wire_fill` receives normalized segment data of shape (N, 8), source indices (K, N) and three real basis weights (K, N, 3). K here is the padded number of contributions per column. It returns an ordinary complex128 tensor of shape (N, N). The [existing C++17 function](../experiments/tensor/fused.cpp) fills the tensor through pointers into checked CPU storage. The bridge sorts basis entries and allocates the result in Torch. There is no new C++ model, solver, Python extension build system or NumPy copy of this matrix.

`antsolve::wire_vjp` implements the first-order reverse pass. It recomputes 32-row tiles using the [same ordinary tensor formulas](../experiments/tensor/wire.py) and applies `torch.func.vjp` to each tile. The adaptive quadrature has data-dependent loop exits. Tracing through them originally failed the dynamic graph test. Isolating this reverse pass as a registered operation with shape functions let PyTorch capture the surrounding computation. Both operators run on CPU. Higher derivatives, tensor subclasses, arbitrary device dispatch and vectorization of the extension remain open. The ordinary tensor path supports the demonstrated batched sweeps.

The extension currently supports single, free-space, ordinary thin-wire systems, the nominal one-wavelength cutoff and two integration rules. Loads are projected with tensor operations. `cpu_plan` chooses ordinary tensors for image ground and EK cases. The full formula is still used for those cases. The specialized fill rejects incompatible requests. GN 2 remains outside both paths. The control and text code is limited to the documented study subset. Executing legacy binaries, generating ground tables and simulating patches all require separate work.

## Same problem, different execution paths

[CPU timings](../benchmarks/results/torch_timings.csv) in milliseconds on an Intel Core Ultra 5 125H. Each call builds the plan, fills the complex matrix, solves and extracts all physical center currents and the feed impedance. The final row additionally computes both complex field components and total gain over 3,660 directions. The historical integration rule is common to all columns.

| Case | PyNEC | Torch, 4 | Torch repeated blocks, 4 | Direct, 4 / 1 | Op, 4 / 1 | Op, 4 / 4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dipole, 21 | 0.27 | 3.66 | — | 0.29 | 0.71 | 0.70 |
| Yagi, 63 | 1.20 | 6.93 | — | 0.52 | 1.00 | 0.97 |
| Regular, 128 | 4.14 | 17.37 | 7.26 | 1.20 | 1.60 | 1.69 |
| Regular, 512 | 77.62 | 263.18 | 20.47 | 18.34 | 18.45 | 11.65 |
| Regular, 1,024 | 385.82 | 645.53 | 53.49 | 93.01 | 101.61 | 49.27 |
| Irregular, 1,024 | 397.13 | 649.47 | — | 93.74 | 95.25 | 52.05 |
| Irregular, 512 plus fields | 150.53 | 320.83 | — | 135.07 | 182.58 | 60.21 |

For a **single thread throughout**, the irregular 1,024-segment case took 1,285.5 ms in ordinary PyTorch and 167.1 ms with the extension. The extension was 2.38× faster than PyNEC even at this thread count. On the irregular 512-segment problem with fields, the single-thread operator path took 165.3 ms to PyNEC’s 150.5 ms. On the Yagi it took 1.48 ms to PyNEC’s 1.20 ms. Output requirements and processor count both change the conclusion.

The two numbers in the table headers give requested assembly and solve thread counts. For the operator, the second count also controls ordinary Torch kernels and field evaluation. Direct uses C++ and NumPy with one OpenBLAS thread. Torch uses its CPU build with MKL. **Compare Direct 4 / 1 with Op 4 / 1** to judge the cost of using the same assembly from two stacks. The 4 / 4 experiment also parallelizes linear algebra. Its advantage cannot be attributed to the extension alone. On the irregular 1,024-segment test the operator’s median solve stage alone went from 59.1 ms to 16.1 ms.

The [regular array](../experiments/linear_algebra/scale.py) has 32 equal segments per rod. The [pure Torch shortcut](../experiments/tensor/repeated.py) computes the first block row. Translation and reflection recover every remaining block. It rejects position changes and independent geometry gradients. The irregular array changes the length and tilt of each wire. It defeats this shortcut. All results still use dense LU. The assembly method should follow the geometry.

The [timing driver](../experiments/tensor/torch_study.py) uses one warm-up per path and rotates order across repetitions. Each entry is a median of seven trials below 256 segments or three above. Thread changes, imports and numerical verification are outside the timers. Native and Torch paths return arrays in their native storage. The PyNEC observations use the existing API extraction, including integrated gain in the field case. This is a comparison of local workflows. There are no GPU measurements. The [repeat run](replay.md) found 421 ms for PyNEC versus 53.3 ms for four-thread PyTorch with the operator on the irregular 1,024-segment problem. Treat the single-thread speedup as roughly 2–2.4× and the four-thread speedup as roughly 7.6–7.9× for this workload.

## Can the same model handle circuits?

[Six TL and NT cases](../benchmarks/results/torch_networks.csv) were evaluated in both input dialects with ordinary tensors and with acceleration enabled. The largest relative feed impedance error versus PyNEC was 1.34e−10, and the relative field error stayed below 8.77e−11. [Example 5](../benchmarks/networks/free/manual5.nec) is a second end-to-end benchmark. It holds the antenna fixed and changes the load on the last of 12 transmission-line terminals.

| Terminations | PyNEC, reused context | Torch | Torch with operator | Already prepared |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.92 ms | 12.92 ms | 3.13 ms | 0.35 ms |
| 5 | 3.73 ms | 13.42 ms | 3.13 ms | 0.42 ms |
| 25 | 12.91 ms | 13.36 ms | 3.25 ms | 0.62 ms |
| 101 | 47.81 ms | 14.66 ms | 4.24 ms | 1.48 ms |

The [whole batch times](../benchmarks/results/torch_circuit.csv) include 37 field directions, currents and gain, and include preparation except for the last column. All paths ran single-threaded. Each batch had a warm-up and eight timed trials with rotated order. The [driver](../experiments/incremental/torch_ports.py) verifies the results against fresh PyNEC simulations. The observed crossover is workload-specific. For a single small job the cost of preparing all responses can exceed the savings.

## What passed

- The [operator and tensor combination](../benchmarks/results/torch_parity.csv) met the original matrix, current, impedance and gain thresholds on 59 eligible core models and 192 variations. The extension handled 39 core and 112 subsequent cases. Plain tensors handled the other 20 and 80. The largest significant matrix-entry error was 1.47e−9 relative. The largest gain error down to 60 dB below peak was 1.88e−7 dB.
- The [deck-to-report run](../benchmarks/results/torch_listings.csv) covered 59 core and seven NBS models in two formats. It checked 136 port rows and 450,720 directions. The worst printed feed norm error was 4.67e−6 relative. The largest tested total gain difference after both input and output quantization was 0.0094 dB. An external report reader still needs to confirm usability.
- [Operator tests](../tests/test_torch_op.py) run PyTorch’s registration checks for both rules, numerical gradient checks, independent endpoint perturbations, a field objective and a full dipole objective through `torch.compile(fullgraph=True, backend="aot_eager")` and backward. The last test verifies graph capture. It gives no evidence for the speed of a code generator.
- On [58 derivatives](../benchmarks/results/torch_derivatives.csv) the worst relative difference from ordinary Torch was 1.71e−11. Centered differences against the accelerated solve at relative step 1e−5 differed by at most 4.19e−6. [Nine termination derivatives](../benchmarks/results/torch_slopes.csv) of resistance, reactance and horizontal gain at θ = 90°, φ = 0° agreed with independently perturbed PyNEC runs within 9.31e−7 relative. This uses the same live reference engine as the rest of the study.

## The price of differentiating

[Forward and backward costs](../benchmarks/results/torch_grad_cost.csv) on an irregular 256-segment model, one thread, medians of five trials. Two dimensionless variables scale the endpoints and wire radii separately. The objective is reflected power fraction into 50 Ω. Both paths keep the same dense complex solve and 32-row tiling for tensor interactions.

| Historical rule | Forward | Backward | Combined | Saved tensor traffic |
| --- | ---: | ---: | ---: | ---: |
| Ordinary Torch | 109 ms | 167 ms | 274 ms | 464.64 MB |
| Torch with operator | 9.8 ms | 284 ms | 294 ms | 2.46 MB |

Each median is taken separately. The byte metric counts every tensor saved by forward autograd hooks, including repeated saves of shared storage. It is distinct from resident memory and from the deduplicated counts in the [other memory experiment](gradients.md). Recomputing the tile derivatives makes this combined workload about 7% slower even though it saves far fewer intermediate values. Keep the ordinary differentiable implementation available. A native derivative kernel deserves investigation only if this reverse pass dominates a real optimization workload. The [discontinuity tests](gradients.md) still apply to either implementation.
