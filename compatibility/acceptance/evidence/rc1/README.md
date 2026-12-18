# NEC-Neo 0.1.0rc1 verification

**The release candidate preserved every recorded historical decision.** Both the [NEC-2 file interface](../../../../README.md#the-nec-2-interface) and the [Python design interface](../../../../README.md#the-python-interface) work with either installed solver. NEC-2 remains the default. Galerkin is experimental.

The [summary](summary.json) comes directly from the historical check. The [verification record](verification.json) identifies the build inputs, wheel, source archive, tested environments and numerical comparisons. The [README comparisons](examples.json) retain the predictions and the independent Fortran results.

## Historical NEC-2

We ran [the compatibility check](../../check.md) on the wheel from `36e61dc` with six workers and a single numerical thread each. The reference reports came from NEC2DX for free fields and the reconstructed January 1981 program for fixed columns. Every applicable profile must pass for a public program to pass.

| Public development set | Programs passing | Profiles passing | Direct comparison to the dev6 candidate |
| --- | ---: | ---: | --- |
| First | 104/105 | 185/186 | 185 identical listings after removing timing records and one identical rejection |
| Second | 80/82 | 139/142 | 142 identical untimed listings |
| Spot checks | 5/5 | 10/10 | 10 identical untimed listings |

All 338 profile comparisons retained their inputs, exit status, diagnostics and side files under the [dev6 comparison procedure](../dev9/README.md#how-we-compared-the-two-builds). The passing profiles cover 113,382,385 printed numerical values. The three [known exceptions](../../check.md#accepted-development-exceptions) are the singular Moxon, the failed coastal reference capture and the network terminal with nearly zero current. These remain development results. [An independent 99% result](../../../../docs/qualification.md) has yet to be demonstrated.

The smoke kit passed 12/12, the generated variants passed 192/192 and the execution sequences passed 81/81. The inventory passed 138/150 programs, including every one of 288 usable profile comparisons. Twelve guarded pairs lack safe reference results. Some inputs occur in several checks.

## The two README examples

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

The [front-page tests](../../../../tests/test_readme.py) also run without Fortran. They execute the printed commands and code, check the slope of gain with a centred height change, repeat the mesh comparison, and regenerate the SVG.

## Moving both solvers into the package

The [113-case replay](../../../../experiments/solvers/README.md#replay-on-existing-inputs) matched its recorded results. The [87-program audit](../../../../experiments/solvers/coverage.md) completed all 171 actions on both methods. It covers 35 card names across the combined set. On bisection, each method completed 86 programs. In the last program bisection would connect two crossing wires. Both methods rejected this change and succeeded with thirds.

We compared the installed wheel directly with the [reviewed dev12 checkout](../dev12/README.md). The [snapshot script](../../../../experiments/solvers/snapshot.py) records digests of unrounded arrays, reports without timings, side files and saved factors, or the reason for a rejection. Its 776 entries combine 200 historical calculations, 288 through the shared NEC-2 wire path and 288 Galerkin calculations. There were 774 successes and two matching contact rejections. All records agreed on the same machine and numerical libraries. Exact digests are a diagnostic for moving code. Numerical acceptance still follows the [historical criteria](../../criteria.md).

## Build and install

A clean clone at `f047012` and a rebuild from its source archive produced the same wheel as the historical comparison. The two source archives also matched. The [build instructions](../../../../docs/release.md) describe the local procedure and the [owner decisions before publication](../../../../docs/release.md#before-publication).

* The archive check verified 155 files and ran 21 tests using the installed package and archived guides. The wheel check verified 79 Python files, both guide examples and ten additional antenna inputs.
* Fresh virtual environments installed the wheel and source archive independently with pip from a local dependency cache. Both passed `pip check`, ran all six Python examples, both README workflows, the CLI restart and the NBS comparison. Rebuilding through pip produced the same wheel.
* On Linux x86-64 with Python 3.12.3, the backend passed 594 tests and the solver suite passed 196 tests with both PyTorch 2.13.0 and 2.6.0 on CPU. The 2.6 test used a CUDA-enabled distribution on the CPU. NumPy versions were 2.5.5 and 2.4.4 respectively. We did not exercise every allowed Python or dependency version.
* The compatibility suite passed 248 tests plus four in the SciPy environment. Design passed 80, mesh selection 62 and the NBS study four. These targets overlap.
* A separate test transferred 152 trusted local results to the installed wheel before and after rendering. It exercised 19 programs, both solvers, original and doubled wire resolution, both report layouts, side files and saved systems.
* The earlier candidate at `e0910bb` reproduced nine design study tables, 13 mesh study tables and the [Yagi gradient check](../phase3/gradient_check.json). The numerical implementation stayed the same through the README revision. The final runtime changes reject directory spellings for a report file and consistently require a parsed program for `execute`.
