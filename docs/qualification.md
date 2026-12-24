# Public NEC-2 compatibility assessments

A program passes when `--compat` agrees with the reference Fortran runs in
**every applicable input format**. This includes the requested calculations,
reported values, layout and external files. Each antenna program gets one
vote. Unsupported decks and unverifiable reference runs count as failures.

## Results

| Public workload | First attempt on unseen inputs | dev6 with original reader | Same wheel and files with reviewed reader |
| --- | ---: | ---: | ---: |
| 105 programs from three sources | [41/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/qualification/decision.json) | [102/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/first/frozen-reader.json) | [104/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/first/decision.json) |
| 82 other programs from 27 projects | [66/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/fresh/decision.json) | [78/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/second/frozen-reader.json) | [80/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/second/decision.json) |

The first two sets came from public sources and were unseen on the first
attempt. Both subsequently informed development. The last column is the
regression baseline. **These results do not establish 99% agreement on
unseen antennas.** For physical accuracy, see the separate [measurement
comparisons](accuracy.md).

## First independent assessment

The first set included 71 xnec2c programs, 18 wireant examples and 16
nec2-rs fixtures. The first run passed 41. Fixes included separating
`GE 1` wire connections from the electrical ground selected by `GN`.
The last unverified Moxon copies segments onto themselves. The Fortran
run signaled invalid arithmetic and division by zero.

## Second independent assessment

The second set drew 82 programs from 27 projects. The reviewed reader
could verify a single-frequency [EX request](single-frequency-ex.md) and
an `RP 1003` pattern that the first reader could not score. The native
listings and candidate results were unchanged for that comparison.

### Two remaining failures

* **Coastal ground, `fresh-9d773292e6918f6e`.** Both native generators signaled underflow and denormals. The capture rule stopped the reference runs, so the program remains a failure. A [separate native study](coastal-reference.md) used the unchanged grids and found 2,330 matching printed fields in each profile. The dev6 wheel produced those same values. Replacing the failed captures with later outputs would change the experiment.
* **Network terminal, `fresh-8b95a9302c2f85e5`.** The second source sets an imaginary voltage of 10⁻¹⁵ V. At terminal segment 20 the wire currents differ by about 2.9 × 10⁻¹⁹ A near 10⁻¹⁵ A. Division by that current produces an impedance of about 1.84 × 10¹³ Ω. The complex discrepancy is 5.35 × 10⁹ Ω against the existing limit of 2.03 × 10⁹ Ω. Both main feed impedances agree at printed precision. This was the only failing observable in 705 numeric fields. Keep the failure and the tolerance. Chasing a particular floating-point evaluation order has low value here.

## Reproducing the result

Five additional [spot checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/spot/README.md)
passed both profiles on first use. The [release replay](release.md#match-the-historical-replay-to-the-wheel)
keeps these five distinct from the two larger sets. It checks results by
program, so an improvement elsewhere cannot hide a regression. For details
see the [original study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/qualification.md) and the [comparison
rules](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/criteria.md).
