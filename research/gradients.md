# Differentiable design with explicit limits

**A useful gradient is feasible for a fixed topology.** Keep the derivative contract separate from the compatibility contract. The historical operator can change branches in response to tiny continuous changes, even when the wire connections stay fixed. A design algorithm must also account for physical modeling error, constraints and the stability of the chosen objective.

## The adjoint in the prototype

Let θ be real design parameters, M the complex tested-field operator, q the excitation and x the expansion coefficients. Let J be a real scalar objective. Define the complex gradient g so the coefficient contribution to the differential is `Re(gᴴ dx)`. The forward and reverse work is

```text
M x = q
Mᴴ y = g
dJ = dJ_direct + Re[yᴴ(dq − dM x)]
```

Differentiating the first equation gives `M dx = dq − dM x`. Left multiplication with the adjoint removes the need to solve separately for each parameter. The second equation reuses the original LU factors and pivots with a conjugate-transpose solve. The direct derivative includes the basis-to-current map, wire length and voltage normalization, the observation operator and the objective's explicit parameter dependence. Omitting those paths is an easy way to obtain plausible, wrong sensitivities.

[study.py](../experiments/gradients/study.py) compares automatic differentiation through the dense solve with an implicit adjoint. The latter detaches the forward solution and differentiates a scalar contraction of the residual with the adjoint at a fixed solution. PyTorch still differentiates assembly and the direct objective in both paths. These tests validate the implicit solve identity and the derivatives of the sampled forward calculation. They do not supply a second independent geometry implementation. See [adjoint antenna optimization](https://www.sos.mcmaster.ca/publications/341.pdf) for the engineering precedent.

## Local checks

The [87 comparisons](../benchmarks/results/gradients.csv) cover three integration rules and 29 parameter/objective pairs per rule. Four dipole lengths, 0.40, 0.475, 0.50 and 0.60 m, times two variables, length and radius, times three objectives, R, X and 50 Ω reflected-power fraction, give 24. A driven pair adds five derivatives of forward linear gain with respect to spacing, series resistance, series reactance, voltage amplitude and phase. All use positive nonzero parameters, so relative difference steps have a simple interpretation.

| Rule | Worst adjoint vs automatic | Worst centered vs automatic at 1e−4 | At 1e−5 | At 1e−6 |
| --- | --- | --- | --- | --- |
| Historical | 1.66e−13 | 3.22e−6 | 4.76e−6 | 2.92e−5 |
| Fixed 6 | 3.19e−13 | 3.22e−6 | 1.95e−6 | 2.80e−5 |
| Moment 6 | 4.62e−13 | 3.22e−6 | 3.62e−6 | 4.94e−5 |

Relative errors divide by the magnitude of the automatic derivative, floored at 1e−12. The smallest step is sometimes worse. Check several step sizes and retain absolute errors near zero. The targets here apply to the tested geometry within a fixed branch.

For an external check on those 29 historical-mode adjoints, [recheck.py](../experiments/gradients/recheck.py) perturbs a separate solver through its public API. The two-port case uses a complex LD 4 load and a phase in radians. The [worst relative error](../benchmarks/results/reference_gradients.csv) against PyNEC centered differences was 3.41e−6 at step 1e−5. This exercises the whole chain from new geometry or excitation to the observed quantity. It does not test a branch crossing.

### Two counterexamples

The [pair spacing test](../benchmarks/results/boundaries.csv) puts corresponding elements exactly at the one-wavelength KH switch after radius regularization. The active branch gives dR/ds ≈ −52.137 Ω/m. At ±1 mm the central slope is −52.023, at ±1 μm it is −12.96, and at ±10 nm it is +3,866. With KH disabled both approaches give about −52.142 Ω/m at the smallest step. The experimental moment rule exhibits the same failure when the switch is enabled.

The [finite-ground test](ground.md) shows a different switch that survives disabling KH. Topology changes, resegmentation, the extended-kernel bend rule, adaptive integration decisions and a maximum over discrete angles pose other risks. Parameter validity needs a domain and explicit warnings when a branch is near a change. A mathematically smooth far-field power objective can still have a poorly conditioned relative derivative at a null.

## Memory cost

Each [memory trial](../experiments/gradients/memory.py) starts a fresh CPU process. Count distinct storages that forward autograd requested for the reverse pass and separately measure the process peak RSS. A 511 by 511 complex128 matrix is 4.18 MB. [Raw data](../benchmarks/results/memory.csv)

| Assembly | Retained MB | Peak process MiB | Forward ms | Backward ms |
| --- | --- | --- | --- | --- |
| Eager | 447.65 | 974 | 356 | 273 |
| 32-row tiles | 448.26 | 884 | 335 | 226 |
| Checkpointed tiles | 8.65 | 391 | 231 | 501 |
| Reused straight-wire offsets | 49.97 | 415 | 66 | 32 |

A tile loop alone keeps all the per-tile gradients alive. Checkpointing reduced retained storage about 52× with recomputation. Offset reuse applies only to this highly regular geometry. RSS includes imports, allocations and backward work. The initial RSS was already about 317 MiB. These timings are single observations. A production reverse pass should stream contractions `Re(y_blockᴴ dM_block x)` and accumulate shape derivatives without holding a dense Jacobian. That implementation remains to be benchmarked.

The [PyTorch operator study](pytorch.md) tested a different memory tradeoff. At 256 irregular segments with the legacy rule, recomputing the assembly derivatives in 32-row tiles reduced the cumulative size of tensors saved during the forward pass from 464.64 MB to 2.46 MB. The forward time dropped from 109 to 9.8 ms. The backward time rose from 167 to 284 ms. This measure counts repeated saves and excludes temporaries created during the reverse pass. It cannot be read as peak process memory. The combined median rose from 274 to 294 ms. The choice of implementation for design work should include backward time and peak resident memory.

## Did the gradient help?

The optimizer was L-BFGS with a strong Wolfe line search in a bounded parameterization, fixed 21 segments per element, free space, a single frequency of 299.792458 MHz and 1 mm wire radius. It used ordinary PyTorch reverse mode on fixed six-point quadrature with KH disabled. The separate implicit adjoint was checked above. Every starting and final geometry was re-evaluated in stock PyNEC with its ordinary defaults. The reported evaluations are closure calls. [Optimization records](../benchmarks/results/optimization.csv)

- Varying dipole length between 0.43 and 0.67 m moved the 50 Ω reflected-power fraction from 52.38% to 3.07% in nine evaluations. The final length was 0.47210 m. R + jX was 70.71 − j4.37 Ω. The objective was reflected power, so a zero reactance is not required.
- Varying three lengths within ±45 mm and two spacings in 0.1–0.3 m gave a three-element Yagi with realized gain along +x increasing from 6.95 to 9.03 dBi in 22 evaluations. The objective minimized the negative log of `G(+x)(1−|Γ|²)`, with `Γ = (Z−50)/(Z+50)`. Both the gain and the match changed. The exact lengths and positions are in the CSV.

The direction of improvement persisted on [five meshes](../benchmarks/results/mesh.csv) from 11 to 161 segments per wire. At 161 the Yagi comparison was 6.82 to 9.03 dBi. Some finer meshes approach unfavorable segment-length-to-radius ratios. These are tests of the software and its objective. They establish neither a global optimum nor the behavior of a manufactured antenna.

## A stronger test of the design loop

We [replayed the initial and final geometries](../benchmarks/results/robustness.csv) in PyNEC under two different kinds of perturbation. For each of 256 draws, each length and gap changes independently by a uniformly sampled fraction in ±1%. Seed 688 fixes the sequence. Both members of a comparison receive the same relative perturbations. At the original frequency, each optimized design beat its baseline on all 256 draws. Radius, orientation and feed placement were fixed. This is a numerical stress test. A fabrication tolerance model would require data about the construction.

At 101 equally spaced frequencies across ±10% of the design frequency, the single-frequency optimum won on only 85 points for the dipole and 62 for the Yagi. The Yagi was especially sensitive. This motivated a [second optimization](../experiments/gradients/band.py) with the same bounds, 21 segments per element, and 11 frequencies in one tensor batch. For scores s to minimize, the loss is `T log Σ exp(s/T)`. For the dipole s is reflected-power fraction with T = 0.01. For the Yagi s is negative realized gain along +x in dB with T = 0.25 dB. L-BFGS used 12 and 62 closure calls respectively. The [verification](../benchmarks/results/band.csv) used ordinary PyNEC on all 101 points, including the 90 frequencies left out of optimization.

| PyNEC observation | Initial | Single frequency | Band | Band at 81 segments per wire |
| --- | --- | --- | --- | --- |
| Dipole worst reflected power | 70.55% | 46.48% | 38.64% | 39.18% |
| Yagi worst realized gain | −4.60 dBi | −1.68 dBi | +5.27 dBi | +5.20 dBi |

![Three-element Yagi realized gain at 101 frequencies for the baseline, tuned center frequency and tuned band, with training samples marked](figures/band.svg)

On the 90 withheld frequencies the 21-segment band design reached at worst 37.98% reflected power and +5.35 dBi respectively. At band center the Yagi gave up gain, from the single-frequency 9.03 dBi to 5.65 dBi. The last gap approaches its 0.10 m lower bound. The result depends on the stated constraints and the discretely sampled frequencies. It gives no guarantee between samples or on a physical antenna.

## Next qualification

Use a held-out set of bent wires, junctions and finite-ground cases with analytic or independently differentiated local terms. Check directional derivatives with random perturbations, a grid of step sizes and absolute tolerances near zero. Reject topology edits in a differentiable session. Rebuild after edits and require trial designs to retain their advantage across a frequency band, mesh refinement and manufacturing perturbations before relying on a design result.
