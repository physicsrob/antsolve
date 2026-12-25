# NEC-2 compatibility results

Use `--compat` or `NEC2()` with the original segmentation. Antsolve
compares fixed-column input with the reconstructed January 1981 listing
and free-field input with NEC2DX. Both reference builds run all ten manual examples.

Each program counts once. To pass, every applicable reader must agree
on the requested calculations, values within the
[stated tolerances](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/criteria.md), report layout and external
files. Unsupported decks and unverifiable reference runs count as failures.
No personal models contribute to the public scores.

## Results

The [development baseline](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/check.md)
keeps the sets separate. The two larger public sets have a history of
their own, below.

| Development set | Programs passing | What it exercises |
| --- | ---: | --- |
| Smoke | 12 / 12 | Basic input, output and sweeps |
| Inventory | 138 / 150 | All 288 comparisons with usable reference data. Twelve guarded comparisons remain unverified. |
| Generated variants | 192 / 192 | Controlled changes to wire calculations |
| First public set | 104 / 105 | 186 program and profile pairs |
| Second public set | 80 / 82 | 142 pairs from other projects |
| Spot checks | 5 / 5 | Ten pairs on a small separate sample |

### How the public results changed

The first column of scores below records the first attempt on unseen
programs. Both sets then informed development. The last two columns
score the same dev6 wheel and files using two versions of the
comparison program. Reviewing that program changed which cases could
be verified.

| Public workload | First attempt on unseen inputs | dev6 with original reader | Same wheel and files with reviewed reader |
| --- | ---: | ---: | ---: |
| 105 programs from three sources | [41/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/qualification/decision.json) | [102/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/first/frozen-reader.json) | [104/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/first/decision.json) |
| 82 other programs from 27 projects | [66/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/fresh/decision.json) | [78/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/second/frozen-reader.json) | [80/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/second/decision.json) |

The final scores measure regression performance. The rate on new,
unseen programs remains unknown. See [measurements](accuracy.md) for
physical accuracy.

## First independent assessment

The first set included 71 xnec2c programs, 18 wireant examples and 16
nec2-rs fixtures. The first run passed 41. Fixes included separating
`GE 1` wire connections from the electrical ground selected by `GN`.
The last unverified Moxon copies segments onto themselves. The Fortran
run signaled invalid arithmetic and division by zero.

## Second independent assessment

The second set drew 82 programs from 27 projects. The reviewed reader
could verify a single-frequency [EX request](excitation-fields.md#when-does-the-impedance-summary-appear) and
an `RP 1003` pattern that the first reader could not score. The native
listings and candidate results were unchanged for that comparison.

### Two remaining failures

* **Coastal ground, `fresh-9d773292e6918f6e`.** Both ground-table generators signalled underflow and denormals, so the [capture rule](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/qualification.md#isolated-capture) stopped the reference runs before either solver ran. A [separate study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/native/coastal.json) matched 2,330 printed fields in each profile using the original grids. The failed capture stays in the score.
* **Network terminal, `fresh-8b95a9302c2f85e5`.** The second source sets an imaginary voltage of 10⁻¹⁵ V. At terminal segment 20 the wire currents differ by about 2.9 × 10⁻¹⁹ A near 10⁻¹⁵ A. Division by that current produces an impedance of about 1.84 × 10¹³ Ω. The complex discrepancy is 5.35 × 10⁹ Ω against the existing limit of 2.03 × 10⁹ Ω. Both main feed impedances agree at printed precision. This was the only failing observable in 705 numeric fields.

## Reproducing the result

The [five spot checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/spot/README.md) passed both profiles on
first use. The [release replay](release.md#match-the-historical-replay-to-the-wheel)
checks the baseline by program, so one improvement cannot hide a regression
elsewhere. The [original study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/qualification.md) records how the two public
sets were selected.
