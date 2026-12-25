# NEC-2 compatibility results

Use `--compat` or `NEC2()` with the original segmentation. We compare
Antsolve against two Fortran reference builds, the reconstructed
January 1981 listing for fixed-column input and NEC2DX for free-field
input. Both run all ten manual examples.

Each NEC-2 input program counts once. For every applicable profile,
the reports must agree on the requested calculations, values within the
[stated tolerances](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/criteria.md), report layout and external
files. Unsupported decks and unverifiable reference runs count as failures.
No personal models contribute to the public scores.

## Results

These are [regression results](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/check.md).
We used both public sets during development, including programs that
failed the first time. Their final scores give no pass rate for unseen
decks. For comparisons with measured antennas see [accuracy](accuracy.md).

| Development set | Programs passing | What it exercises |
| --- | ---: | --- |
| Smoke | 12 / 12 | Basic input, output and sweeps |
| Inventory | 138 / 150 | All 288 comparisons with usable reference data. Twelve guarded comparisons remain unverified. |
| Generated variants | 192 / 192 | Controlled changes to wire calculations |
| First public set | 104 / 105 | 186 program and profile pairs |
| Second public set | 80 / 82 | 142 pairs from other projects |
| Spot checks | 5 / 5 | Ten pairs on a small separate sample |

### How the public results changed

The first score records the initial run on unseen programs.
The last two columns compare the same dev6 wheel and files with two
versions of the program that reads the results. Changes to the reader
alone let us verify two more programs in each set.

| Public workload | First attempt on unseen inputs | dev6 with original reader | Same wheel and files with reviewed reader |
| --- | ---: | ---: | ---: |
| 105 programs from three sources | [41/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/qualification/decision.json) | [102/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/first/frozen-reader.json) | [104/105](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/first/decision.json) |
| 82 other programs from 27 projects | [66/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/fresh/decision.json) | [78/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/second/frozen-reader.json) | [80/82](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/second/decision.json) |

## First independent assessment

The first set included 71 xnec2c programs, 18 wireant examples and 16
nec2-rs fixtures. Fixes included separating
`GE 1` wire connections from the electrical ground selected by `GN`.

The [reviewed reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/qualification.md#how-much-the-reader-changes-matter)
recognized an `RP 4` screen in free space and allowed one printed
increment in the squared pivot magnitude of a warning. The tolerances
on impedance, power, gain, current and fields stayed the same.

One Moxon, `xnec2c-71f582bacaccfa0f`, still fails. It copies segments
onto themselves. NEC2DX signaled invalid arithmetic and division by
zero. Antsolve rejects the resulting zero-length transmission line.

## Second independent assessment

On the second set the reviewed reader
could verify a single-frequency [EX request](excitation-fields.md#when-does-the-impedance-summary-appear) and
an `RP 1003` pattern that the first reader could not score. The native
listings and candidate results were unchanged for that comparison.

### Two remaining failures

* **Coastal ground, `fresh-9d773292e6918f6e`.** Both ground-table generators signalled underflow and denormals, so the [capture rule](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/qualification.md#isolated-capture) stopped the reference runs before either solver ran. A [separate study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/native/coastal.json) matched 2,330 printed fields in each profile using the original grids. The failed capture stays in the score.
* **Network terminal, `fresh-8b95a9302c2f85e5`.** The second source sets an imaginary voltage of 10⁻¹⁵ V. At terminal segment 20 the wire currents differ by about 2.9 × 10⁻¹⁹ A near 10⁻¹⁵ A. Division by that current produces an impedance of about 1.84 × 10¹³ Ω. The complex discrepancy is 5.35 × 10⁹ Ω against the existing limit of 2.03 × 10⁹ Ω. Both main feed impedances agree at printed precision. This was the only failing observable in 705 numeric fields.

## Reproducing the result

For a smaller check, compare a [quarter-wave vertical or a Yagi](validation.md#a-complete-report-comparison)
with native NEC2DX. The [deck limits](backend.md#current-scope) and
[restart rules](ngf.md) explain which programs and saves to use.

The [five spot checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/dev6/spot/README.md) passed both profiles on
first use. The [release replay](release.md#match-the-historical-replay-to-the-wheel)
checks the baseline by program, so one improvement cannot hide a regression
elsewhere. The [original study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/qualification.md) records how the two public
sets were selected.
