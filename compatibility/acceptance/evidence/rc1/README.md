# NEC-Neo 0.1.0rc1 verification

**The release candidate preserved every recorded historical decision.** Both the [NEC-2 file interface](../../../../README.md#run-an-existing-model) and the [Python design interface](../../../../docs/design.md) work with either installed solver. NEC-2 remains the default. Galerkin is experimental.

The [summary](summary.json) comes directly from the historical check. The [verification record](verification.json) identifies the build inputs, wheel, source archive, tested environments and numerical comparisons. The [antenna comparisons](examples.json) retain the predictions and the independent Fortran results.

## Historical NEC-2

We ran [the compatibility check](../../check.md) on the wheel from `36e61dc` with six workers and a single numerical thread each. The reference reports came from NEC2DX for free fields and the reconstructed January 1981 program for fixed columns. Every applicable profile must pass for a public program to pass.

| Public development set | Programs passing | Profiles passing | Direct comparison to the dev6 candidate |
| --- | ---: | ---: | --- |
| First | 104/105 | 185/186 | 185 identical listings after removing timing records and one identical rejection |
| Second | 80/82 | 139/142 | 142 identical untimed listings |
| Spot checks | 5/5 | 10/10 | 10 identical untimed listings |

All 338 profile comparisons retained their inputs, exit status, diagnostics and side files under the [dev6 comparison procedure](../dev9/README.md#how-we-compared-the-two-builds). The passing profiles cover 113,382,385 printed numerical values. The three [known exceptions](../../check.md#accepted-development-exceptions) are the singular Moxon, the failed coastal reference capture and the network terminal with nearly zero current. These remain development results. [An independent 99% result](../../../../docs/qualification.md) has yet to be demonstrated.

The smoke kit passed 12/12, the generated variants passed 192/192 and the execution sequences passed 81/81. The inventory passed 138/150 programs, including every one of 288 usable profile comparisons. Twelve guarded pairs lack safe reference results. Some inputs occur in several checks.

## The 14-element Yagi

The [front page](../../../../README.md#suppress-the-rear-lobes-of-a-14-element-yagi) uses the [4 mm version of DK7ZB’s 70 cm Yagi](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm). We reconstructed the published dimensions and used the default NEC-2 solver in the [optimization](../../../../examples/yagi_rejection.py). PyTorch varied all 14 lengths and 12 interior positions on 266 segments at 430, 435 and 440 MHz. The [cut list](../../../../docs/yagi.md#cut-list) rounds both positions and lengths to whole millimetres.

Fortran NEC2DX and NEC-Neo read both 322-segment decks unchanged. Each listing had 31,150 lines. We omitted one banner, 41 matrix timing lines and one final run time. All **29,602 pattern rows and 82 feedpoint rows** matched exactly across the pair. The 615 differing lines were in the current tables, where the printed z coordinate was negative zero in NEC2DX and positive zero in NEC-Neo. Neither deck contributes to the historical scores.

| Input | Minimum front-to-rear | Minimum realized gain | Maximum SWR | Identical lines after exclusions |
| --- | ---: | ---: | ---: | ---: |
| [DK7ZB geometry](../../../../examples/yagi-dk7zb.nec) | 18.93 dB | 15.96 dBi | 1.88:1 | 30,738 / 31,107 |
| [Redesign](../../../../examples/yagi-redesign.nec) | 29.12 dB | 16.22 dBi | 1.29:1 | 30,861 / 31,107 |

We used the printed Fortran tables for these figures. At each 250 kHz step we found the maximum gain from 90° through 270° in 1° steps and subtracted it from the gain at 0°. Both minima occurred at 440 MHz. The [record](examples.json) retains the input hashes, listing hashes, feed impedances, peak rear gains, forward gains, rejection, SWR and realized gain at each frequency. Calculating with unrounded NEC-Neo values gives a minimum original realized gain of 15.95 dBi.

The [five timing pairs](../../../../benchmarks/results/yagi_search.json) measure the first trial to reach 25 dB of rejection, 16 dBi of realized gain and SWR no higher than 1.5 at all three design frequencies. L-BFGS took 14 trials and a median of 8.1 s. COBYQA took 142 trials and a median of 24.4 s. Each timing includes its optimizer’s work through the qualifying trial. The [comparison procedure](../../../../docs/yagi.md#what-gradients-bought-us) separates this timing from the final design check. The [additional checks](../../../../experiments/design/README.md#rear-rejection-on-a-14-element-yagi) vary the solver, segmentation and construction errors.

### Construction errors

The [tolerance example](../../../../examples/yagi_tolerances.py) differentiates SWR with respect to all 26 dimensions in millimetres at each of the three design frequencies. We verified all 78 slopes using centred changes of ±0.001 mm. The largest contributions were the lengths of the first two directors. Halving those two error bounds predicted a 50.3% reduction in summed SWR variance. The [Fortran replay](../../../../benchmarks/results/yagi_swr.csv) gave 48.8%.

A second fit trained on 11 construction scenarios, keeping 21 segments per element and using the same three frequencies. The nominal-only control used the same loss on one scenario. Both PyTorch environments reproduced every whole-millimetre dimension of each cut list. The [robust deck](../../../../examples/yagi-robust.nec) uses 23 segments per element for verification. Fortran NEC2DX found minimum rear rejection of 28.53 dB, minimum realized gain of 16.17 dBi and peak SWR of 1.16. All 14,801 pattern rows and all 41 feed rows matched the installed solver. Of 31,107 fixed lines, 30,777 matched exactly. The current table contained 328 differences in the sign of zero and two differences of 0.001° in phase on segments 287 and 289 at 431 MHz. The [record](examples.json) includes both phases.

On the [256 paired builds](../../../../benchmarks/results/yagi_builds.csv), the starting design passed 197, two tighter director cuts passed 223, the nominal-only refit passed 201 and the robust refit passed 241. The acceptance limits were 25 dB front-to-rear, 16 dBi forward realized gain and SWR ≤ 1.5 at all 41 frequencies. All 15 failures of the robust design missed the pattern requirement. The [mesh repeats](../../../../docs/tolerances.md#where-the-result-depends-on-the-model) show why these counts apply to a particular discretization. The [research procedure](../../../../experiments/design/yagi-builds.md) identifies which samples informed the search. These simulations are outside the historical compatibility sets.

The [higher gain margin](../../../../examples/yagi-margin.nec) follow-up changed the gain penalty threshold from 16.25 to 16.45 dBi. All 41 feeds and all printed gains matched Fortran. One θ field magnitude at 436.25 MHz and 259° printed as 5.94690E-02 in Fortran and 5.94691E-02 in NEC-Neo. In the current tables 328 segment coordinates differed in the sign of zero. We repeated the comparison on [32 new sets of errors](../../../../experiments/design/evidence/yagi_margin.csv), requiring the same build to pass at 19, 23 and 27 segments per element. The higher-margin design passed 30 compared with 24 for the first robust design.

## The three-element Yagi

The [trimming example](../../../../examples/README.md#trim-a-70-cm-yagi) uses another pair of free-space models outside the historical scores. The [optimization](../../../../examples/trim_yagi.py) shortened each element independently. It used 45 segments, Galerkin and just three frequencies. The nearest whole-millimetre lengths were 345, 320 and 282 mm for the reflector, driven element and director.

We ran both 69-segment decks in [Fortran NEC2DX](../../../fortran/README.md) at every integer MHz from 420 to 450. The [record](examples.json) includes all 62 printed input impedances and forward gains, plus the SWRs and realized gains calculated from those values. The [plot](../../../../docs/figures/generate_yagi.py) uses the unrounded NEC-Neo results.

| Deck | Highest SWR from NEC2DX | Lowest forward realized gain from NEC2DX | Matching lines outside the banner and timings |
| --- | ---: | ---: | ---: |
| [Original](../../../../examples/yagi-original.nec) | 11.44 | 1.93 dBi | 6,551 / 6,582 |
| [Trimmed](../../../../examples/yagi-trimmed.nec) | 1.85 | 7.09 dBi | 6,582 / 6,582 |

Each listing contains 6,615 lines, including 31 matrix timing lines, one run time and one banner line. We compared the remaining bytes, including line endings. On the original antenna the sign of a printed zero coordinate differs once per frequency. On the trimmed antenna the hashes match. Recomputing realized gain with full precision gives a minimum of 7.08 dBi on the trimmed design. The [validation guide](../../../../docs/validation.md#a-complete-report-comparison) explains the last digit.

We also ran `nec-neo --solver galerkin examples/yagi-trimmed.nec -o gal.out` and solved the rounded Python geometry on the same 69 segments. Both met the targets at all 31 frequencies. The model’s highest SWR was 1.88 and its lowest realized forward gain was 7.11 dBi. To reproduce the latter check, run this from `examples/`.

```python
import torch
from trim_yagi import Galerkin, SWEEP_MHZ, mesh, response

lengths_mm = torch.tensor([345, 320, 282], dtype=torch.float64)
gain, swr = response(Galerkin(), lengths_mm, mesh(11), SWEEP_MHZ)
print(f"Worst SWR {swr.max():.2f}, minimum forward realized gain {gain.min():.2f} dBi")
```

## The vertical and dipole examples

For the [quarter-wave vertical](../../../../examples/vertical.nec), both the installed CLI and the Python call produced the same 598 lines as NEC2DX after excluding the banner and four timing lines. This count includes all 273 rows of the three radiation patterns. The two SHA-256 digests in [the record](examples.json) cover the remaining ASCII bytes including line endings.

For the horizontal dipole, the reference input has three straight wires. The two arms have 20 or 100 segments each. A one-volt source drives the intervening 5 cm wire. The NEC angle from the vertical is 75° for a 15° elevation and 30° for a 60° elevation. We kept the same 14.2 MHz frequency, ground properties and broadside azimuth throughout.

| Height | Segments | NEC2DX at 15° | NEC-Neo NEC-2 at 15° | Galerkin at 15° |
| ---: | ---: | ---: | ---: | ---: |
| 6 m | 41 | 0.96 dBi | 0.96 dBi | 0.18 dBi |
| 12 m | 41 | 7.07 dBi | 7.07 dBi | 6.29 dBi |
| 6 m | 201 | 0.17 dBi | 0.17 dBi | 0.18 dBi |
| 12 m | 201 | 6.29 dBi | 6.29 dBi | 6.29 dBi |

The vertical and the four dipole checks use [the pinned native executable](../../../fortran/README.md). At both heights and both resolutions the default solver agreed with the printed NEC2DX impedance and both gain samples. We also calculated the dipole through both interfaces with each solver. The largest difference between interfaces was below 10⁻¹³ Ω for impedance and 10⁻¹³ dB for gain. This direct comparison checks how the APIs represent a design. [Comparison with measured antennas](../../../validation/nbs.md) is a separate experiment.

From the research checkout, run the [reference comparison](../../../../tests/readme_reference.py) with the path to the existing native build.

```sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m tests.readme_reference --build .build/reference
```

The [14-element checks](../../../../tests/test_yagi_rejection.py), [tolerance checks](../../../../tests/test_yagi_tolerances.py) and [other documentation tests](../../../../tests/test_readme.py) run without Fortran. They execute the README’s Python model and CLI command, repeat the trimming and rear rejection searches, verify the decks and regenerate all seven SVGs. For the 14-element design we checked all 26 derivatives with centred differences at the starting geometry. A step of 0.00001 in each dimensionless variable gave a largest relative difference of 2.1 × 10⁻⁷ on PyTorch 2.13. For the trimming objective we used a centred change of 0.001 mm in each length.

## Moving both solvers into the package

The [113-case replay](../../../../experiments/solvers/README.md#replay-on-existing-inputs) matched its recorded results. The [87-program audit](../../../../experiments/solvers/coverage.md) completed all 171 actions on both methods. It covers 35 card names across the combined set. On bisection, each method completed 86 programs. In the last program bisection would connect two crossing wires. Both methods rejected this change and succeeded with thirds.

We compared the installed wheel directly with the [reviewed dev12 checkout](../dev12/README.md). The [snapshot script](../../../../experiments/solvers/snapshot.py) records digests of unrounded arrays, reports without timings, side files and saved factors, or the reason for a rejection. Its 776 entries combine 200 historical calculations, 288 through the shared NEC-2 wire path and 288 Galerkin calculations. There were 774 successes and two matching contact rejections. All records agreed on the same machine and numerical libraries. Exact digests are a diagnostic for moving code. Numerical acceptance still follows the [historical criteria](../../criteria.md).

## Build and install

The documentation and example update at `8587268` produced the same wheel as the historical comparison. Rebuilding from the new source archive gave the same wheel bytes. The [build instructions](../../../../docs/release.md) describe the local procedure and the [owner decisions before publication](../../../../docs/release.md#before-publication).

* The archive check verified 180 files and ran 41 tests using the installed package and archived guides. The wheel check verified 79 Python files, both guide examples and ten additional antenna inputs.
* Fresh virtual environments installed the wheel and source archive independently with pip from a local dependency cache. Both passed `pip check` and ran all nine Python examples, the seven file comparisons, the independent NEC2DX checks and the NBS comparison. Rebuilding through pip produced the same wheel.
* On Linux x86-64 with Python 3.12.3, the backend passed 620 tests and the solver suite passed 196 tests with both PyTorch 2.13.0 and 2.6.0 on CPU. The 2.6 test used a CUDA-enabled distribution on the CPU. NumPy versions were 2.5.5 and 2.4.4 respectively. We did not exercise every allowed Python or dependency version.
* The compatibility suite passed 248 tests plus four in the SciPy environment. Design passed 80, mesh selection 62 and the NBS study four. These targets overlap.
* A separate test transferred 152 trusted local results to the installed wheel before and after rendering. It exercised 19 programs, both solvers, original and doubled wire resolution, both report layouts, side files and saved systems.
* The earlier candidate at `e0910bb` reproduced nine design study tables, 13 mesh study tables and the [Yagi gradient check](../phase3/gradient_check.json). The numerical implementation stayed the same through the README revision. The final runtime changes reject directory spellings for a report file and consistently require a parsed program for `execute`.
