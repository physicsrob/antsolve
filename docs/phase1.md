# Phase 1 compatibility results

This report preserves the initial package baseline. See [Phase 2](phase2.md) for subsequent coverage and current limits.

The [installable backend](backend.md) reads NEC-2 input, solves voltage-driven wire models in PyTorch and returns both structured results and a traditional listing. Its first development run matched the 1981 and NEC2DX references on **111 of the same 150 model IDs**. The release goal of 99% on representative models is open. The 75 reserved models have not been evaluated.

## Results by suite

A pass requires matching execution and observation identity, numerical values within the [declared limits](../compatibility/acceptance/criteria.md) and the required printed layout. Each single-profile comparison used the original bytes for that profile. A joint pass requires both comparisons. Failures, unsupported cases and guarded reference jobs stay in the denominator.

| Development suite | 1981 fixed | NEC2DX free | Both profiles |
| --- | ---: | ---: | ---: |
| [Smoke kit](../compatibility/acceptance/evidence/smoke/scorecard.tsv) | 11/12 | 11/12 | 11/12 |
| [Inventory](../compatibility/acceptance/evidence/inventory/scorecard.tsv) | 113/150 | 114/150 | 111/150 |
| Public examples within that inventory | 17/39 | 17/39 | 17/39 |
| Diagnostic examples within that inventory | 96/111 | 97/111 | 94/111 |
| [Seeded wire variants](../compatibility/acceptance/evidence/variants/scorecard.tsv) | 192/192 | 192/192 | 192/192 |

Keep these suites separate. The smoke and inventory inputs overlap. The seeded variants provide 16 examples in each of 12 familiar wire families. Counting them as new representative families would inflate the score. No personal antenna contributed to these results.

The smoke kit covers free-space, loaded and folded dipoles, phased feeds, a monopole, an inverted V, perfect and simple finite ground and three sweep programs. Both versions of `horizontal_g2` explicitly request the unsupported Sommerfeld model. The [public breakdown](../compatibility/acceptance/evidence/inventory/summary.tsv) shows all three dipoles, three loops, three Yagis, two verticals, one loaded example, four arrays and one network passing. All six separate [network controls](networks.md) passed. The 11-line network control based on manual example 5 is distinct from the full public `guide05` deck, which requests additional output.

The [81 control programs](../compatibility/sequences/README.md) give an additional NEC2DX check. All 79 supported programs passed full listing comparisons. Two requests combine near fields with extended kernels or ground and are explicitly rejected. The 36 fixed-column grammar controls check both successes and input errors, including comment label case.

## What changed numerically

The earlier independently assembled wire systems had a worst relative coefficient difference of 0.00828 on the [14 historical traces](../compatibility/trace_1981/README.md). The new [unrounded measurements](../compatibility/acceptance/evidence/unrounded.tsv) give **6.06 × 10⁻¹¹** for those coefficients. The package path, including parsing and LU factorization, had a largest absolute feed-impedance discrepancy of **1.37 × 10⁻⁹ Ω** and a largest relative complex far-field discrepancy of **6.07 × 10⁻¹¹**. The [numerical notes](numerics.md) list the historical constants, algorithm choices and array order.

The seeded trials independently compare the assembled system, drives, currents, impedances and fields to unrounded [fixed](../compatibility/acceptance/evidence/nec.tsv) and [free](../compatibility/acceptance/evidence/nec2dx.tsv) Fortran captures. Each profile covers 218,156 matrix entries, 208 feeds and 587,520 directions. The maximum absolute feed discrepancy across both profiles was 4.68 × 10⁻⁹ Ω. The full-package replay then read the same ordinary decks and compared the listings.

The passing inventory reports differ in 9,861 of 3,250,658 decoded fixed-profile fields and 11,524 of 3,354,300 decoded free-profile fields. Of these changes, 5,131 fixed and 6,247 free cross the gain floor. The [per-observable results](../compatibility/acceptance/evidence/inventory/observables.tsv) preserve the largest errors relative to the limits. Complex field comparisons still apply at nulls. None of the compared feeds or resolved gains failed. Matching historical calculations does not validate physical accuracy.

## Remaining work

Of the 39 inventory IDs without a joint pass, 34 are unsupported in at least one runnable profile. The other five pass in one profile and lack a safe comparison in the other. Nine fixed inputs and three free inputs have reference guards, with some overlap between guarded and unsupported IDs across profiles.

| Primary obstacle | Model IDs without a joint pass | Next check |
| --- | ---: | --- |
| Sommerfeld ground | 12 | Verify the ground table, frequency identity, interpolation and field corrections against the existing native captures. |
| Surface examples | 12 | Extend the independent reader for surface rows. Resolve patch geometry and current ordering before implementing matrix blocks. |
| Public arrays | 5 | Four decks request the NEC2DX PL file extension. One uses an interior junction on a boom. Verify side files and connection rules explicitly. |
| Multiple jobs or special diagnostics | 4 | Separate the three multi-job guide decks from `guide05`, which needs an excitation diagnostic and normalized directive patterns. |
| Ground-wave pattern | 1 | Add independent coverage of the cylindrical field columns in `test299`. |
| Guard only | 5 | Preserve the native size and token limits. Assess profile applicability before defining a release denominator. |

The historical layout projects the 1981 storage partition for applicable sizes. It identifies this emulation in the banner and uses actual CPU times. The backend creates no native matrix files. The evidence concerns listings, numerical arrays and the tested interpreter behavior. It does not establish external file compatibility, coverage of every card combination or general release readiness.

## Reproduce

Run the [backend tests](../Makefile) with PyTorch and NumPy. The first command uses only checked-in inputs and expectations. The second needs a completed [compatibility replay](../compatibility/reproduce.md). The third uses the separately generated variant reports described in the [comparison guide](../compatibility/acceptance/README.md). Use the interpreter containing the project dependencies.

```sh
make test-backend
make measure-backend BACKEND_STUDY=.build/recovered-run
make measure-variants BACKEND_VARIANTS=.build/variants
```

The measured environment was Python 3.12.3, PyTorch 2.13.0+cpu and NumPy 2.5.5 with one CPU thread per library. The comparison commands check every previous passing model individually. The [fixed-topology design check](gradients.md) is a separate validation experiment.
