# Numerical architecture review

This review records an earlier development build. See the [current solver interface](solver-interface.md) and [decision on the default](galerkin.md) for current behavior.

**Keep factor and solution reuse local to one execution stream.** The existing [scheduler](../antsolve/program.py), [system preparation](../antsolve/system.py) and [executor](../antsolve/backend.py) have separate responsibilities. This review found no reason to replace them before testing a second method.

## What the reuse checks establish

The [state tests](../tests/test_review_numerics.py) ran 81 [control sequences](../compatibility/sequences/README.md), 12 fixed-column [network sequences](../compatibility/lifetimes/__init__.py) and manual examples 1–9. The original schedules contained 200 matrix setups, 28 additional drives on existing factors and 54 actions reusing previous solutions. We also ran each of the 282 resolved actions alone, forcing a fresh matrix and solve. Currents, charge, impedance, power and complex fields agreed throughout. Both paths share the parser and kernels, so this checks reuse only. The [historical comparisons](qualification.md) remain necessary.

A second test shows why a broader cache could give plausible wrong answers. We saved the [same dipole](../compatibility/frozen/__init__.py) twice, once bare and once with a 9 Ω feed load. Both continuations added the same seven segments. Their model, job number and `KH` compared equal. The resulting impedances in **both** profiles were 104.5054 + j50.6878 Ω and 113.5054 + j50.6878 Ω respectively. The extra load resides in the saved operator. Repeating the first solve restored its original impedance.

Within a single stream, each job has a fixed saved input. Across calls, the same structural key can denote different saved factors or a different live [ground grid](ground-lifetime.md). Keep those inputs bound to the execution. Preserve the [factor interface](../antsolve/kernels/extension.py) for solving one or several drives in physical order. Dense, saved and extended systems already share it.

Reproduce with `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m unittest tests.test_review_numerics`.

## Before enabling a second method

1. **Choose the method once per run.** Default to NEC-2. Carry the same selection through `simulate`, `execute` and `wire_plan` and record it on results. Compare the direct [tensor solve](../antsolve/kernels/wire.py) against the factored program path on a shared supported case. Keep file dialect and report layout independent. If a method changes segmentation or connections, rebuild geometry before scheduling.
2. **Check the whole calculation.** The [wire profile](../antsolve/kernels/profile.py) supplies constants to the numerical plan. [Gain normalization](../antsolve/pattern.py) and [SOMNEC](../antsolve/kernels/somnec/generator.py) also use NEC-2 constants directly. Verify that the basis, drive, operator, current recovery, fields and power budget share compatible units and conventions. Reject unsupported combinations before the first solve.
3. **Reserve native files for NEC-2.** [WG/GF](ngf.md) omits the original kernel controls and has no identifier for a new method. Reject these actions for a new method unless interoperability has been demonstrated. Keep legacy regression results separate from [physical validation](../compatibility/validation/log.md).
