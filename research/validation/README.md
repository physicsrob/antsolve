# Antenna measurements we can use without a lab

The [accuracy guide](../../docs/accuracy.md) compares NEC-2, OpenNEC
and Antsolve against published measurements. The [fixture comparison](reconstruction/README.md)
keeps both the original predictions and the results with more of the
apparatus represented. The [original antenna table](expanded/comparisons.csv),
[sphere patterns](expanded/sphere-map.csv) and [dielectric scattering readings](expanded/cube.csv)
retain the [original model choices](expanded/README.md). The
[two-solver study](paired/README.md) records the feed and mesh controls.
The [report instructions](publication/README.md) reproduce the 18
experiment pages, seven-page summary and four comparison CSVs locally.

The [finite square](square/wire.md) and [circular disk](monopole/results.md)
comparisons include wire grids in both NEC-2 and OpenNEC. Changing the
return conductor changes the answer in all three programs. Each study
also checks how much power the lossless model radiates.

**We can test the solver against real antennas now.** Start with two
dipoles on a measured range. Then change one thing on an otherwise
unchanged antenna, such as its height, a dielectric block or a wire
jacket. The change often tells us more about the physics than a single
impedance reading.

A dielectric block inside a wire loop lowered the measured resonance
by about **9.4%**. The [round wire](roundloops/README.md) predicted **9.6%**
and the [earlier flat strip](loop/README.md) predicted **9.5%**. The same
models predicted 28.1 and 28.9 mS of conductance at a point where the
graph reads 23.5 mS. Agreement on resonance leaves a substantial
discrepancy in feed impedance.

## What we tested with Antsolve

| Experiment | What we learned | Evidence |
|---|---|---|
| [A dipole and a sphere](expanded/sphere.md) | Changing frequency reverses the main beam at 10 mm spacing. The model reproduces the reversal but favors the wrong side in one of the two 20 mm runs. | [Rolly et al.](https://www.nature.com/articles/srep03063), Figs. 2–3. The 114 readings from the color map and the 72 polar radii include two views of the same patterns. |
| [Three or five Yagi elements](yagi/README.md) | Antsolve predicts 2.24 dB more forward gain. NBS measured 2.1 dB. The model picks the wrong antenna for front-to-back ratio in five variations. We also checked the [strongest rear lobes on all six arrays](yagi/sector.md). | [NBS TN 688](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17). Same campaign as the six-array comparison. |
| [NBS dipole range](nbs/README.md) | Across 36 measured losses, Antsolve's mean absolute error was 0.26 dB horizontal and 0.75 dB vertical. Two vertical readings missed the facility's worst-case measurement budget. | [FitzGerrell, Table 1](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14). Direct numerical table, specified scan limits and port impedance. |
| [Georgia Tech dipole](dipole/README.md) | The broadside gain shape tracks the measurement. The first reactance zero is about 930 MHz predicted versus 948 MHz measured. Feed mismatch matters more than gain alone suggests. | [Hertel, Figs. 7.28–32](https://www.hertel.us/publications/thesis.pdf#page=188). Digitized vector plots. The plotted gain, impedance and realized gain do not fully reconcile. |
| [HF vertical with four radials](radials/README.md) | Raising the base and radials from 6 to 48 inches reduced resistance by 8.2 Ω measured and 5.7 Ω modeled. | [Severns, Table 1](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2). The soil estimate comes from a probe. Radial insulation and the exact base are unresolved. |
| [Loop around a dielectric block](loop/README.md) | Strong loading shifts the resonance substantially. The conductance and bandwidth deserve separate tests. | [Tulyathan, Section III](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=18). Five physical cases. Antsolve's surface solver ran three of them with a flat strip and image-plane approximation. |
| [Dipoles beside two lossy liquids](liquid/README.md) | Antsolve gets the direction of the change in R and X at three frequencies. Absolute impedance misses by 8.7–22.3 Ω. A separate calculation shows a 2 mm tank wall moves Z by as much as 8.3 Ω and the change between liquids by at most 0.51 Ω. | [SPEAG calibration certificates and later checks](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=53). Measured material properties and feed impedances. Antsolve uses a homogeneous half-space. |

![Differences between predicted and measured loss at each frequency, polarization and distance. Both large discrepancies are at 30 m.](nbs/error.png)

The NBS comparison is the best starting point for a repeatable antenna
benchmark. We calculated 12,036 receiver positions to get **36**
minimum losses. The shaded region represents the authors' instrument
and setup budget. The [two largest
misses](nbs/README.md#what-happened) survive mesh checks. NBS's own
calculation misses in the same direction on each of those two rows.

## What the independent checks add

| Question | Result and scope |
|---|---|
| Can a finite sheet explain an apparent error in wire resistance? | [York's twelve rods](york/README.md) show that a circular approximation to a square sheet helps on the four longest rods and hurts on the six shortest. The research finite-element model exposes sensitivity to the edges. |
| Can we score a measured antenna without guessing its reference-plane delay? | Magnitude is invariant under a matched lossless delay. On [14 configurations predicted before opening the traces](monopole/results.md), mean absolute magnitude error was 0.01140 for Antsolve and 0.03337 for both wire programs. The finite wire screens fail the energy check. |
| Can we separate wire coating from the feed? | [Cambridge cutback measurements](cutback/README.md) on three wire lengths isolate phase velocity. A cylindrical Maxwell solution reproduces the change in phase index to 0.00145 mean absolute difference. Both bare and coated predictions are systematically low. |
| Can the reporting plane explain the reflection error? | On a [750 MHz image line](transitions/image-line.md) six of seven reserved rows miss the 0.05 target at the arm axes. A 1.73–4.57 mm shift toward the source could account for the errors. [Another line](../../experiments/lab/bench/README.md) misses even in magnitude. |
| Can we measure conversion from balanced to common mode? | [Cambridge's two- and three-wire measurements](modes/README.md) let us reconstruct the received common power fraction. The medians below 1 GHz differ by 8.54 dB. A [2° source change](modes/README.md#how-well-balanced-is-the-source) can shrink that difference to 0.36 dB. A [model of the tapered launchers](transitions/README.md) missed the three-wire common fraction by 10.3 dB on average over 11 frequencies. |

The [source review](sources.md) covers more measured cases, reasons
to exclude some tempting comparisons and methods for testing the equations
without a laboratory. The [document list](documents.csv) gives links,
locators and hashes. These experiments use published designs throughout.

## What I would do next

1. **Keep two small checks in regular development.** Use one complete
   143 MHz NBS height scan and the first Georgia Tech dipole resonance.
   Preserve the full sweeps as periodic comparisons. Record changes
   in the predicted observables and in the disagreement with measurement
   separately. A regression tolerance on a calculation answers a different
   question from an experimental uncertainty.
2. **Make the next coating test differential.** Compare phase changes
   on several lengths before returning to the
   [Ohio State coated dipole](../../experiments/lab/paper/README.md).
   Keep the [Belgrade sleeve data](../../experiments/lab/belgrade/README.md)
   sampled at their actual frequencies. Then check whether one model can
   explain both the propagation and the finite antenna with unchanged
   material assumptions.
3. **Check the current on both conductors of a terminated feeder.**
   The [two-wire dipole](../../experiments/lab/bench/README.md) tests
   differential reflection. [Cambridge](transitions/README.md) tests
   conversion at the receivers. Neither measures metal currents along
   an unbalanced feeder. Use the Ohio State block as the separate
   check of feedback from a solid dielectric. We found no
   sufficiently specified public measurement of the entire
   [insulated doublet, feed line, wall and soil](../../docs/insulated-doublet.md).
   Keep the [independent volume calculation](../../experiments/field/panel/README.md)
   and power checks for the combined system.

These are open comparisons unless explicitly reserved. Count papers
that reuse the same measurements as one experimental campaign.
For a new test, save the dimensions, source plane, material ranges, sample
frequencies, scoring rule and predictions before reading the response.
Report the misses. Separate experimental uncertainty, digitization, geometry
assumptions and numerical convergence.

## Reproduce

From the checkout, the first command checks the saved records in under
a second with standard Python. It prints the main comparisons without
running solvers or downloading data. The second runs the [short Antsolve
comparison](quick.py) from step 1 above. It took 22 seconds on one local
CPU and reports both the measurement difference and the change since
the saved run. Each linked study gives its full replay, assumptions
and limitations.

~~~sh
python -S -m research.validation.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.quick
~~~

Use the project Python environment for Antsolve, NumPy for the measured
wire matrices and SciPy for the independent cylinder and disk comparisons.
The plots can be regenerated with Matplotlib via
`python -m research.validation.figures`. Only the explicit `--fetch`
options on the two measured-data readers use the network. The original
papers and instrument exports stay outside the repository. No solver
defaults or release thresholds change as a result of this study.

### Cost of repeating the calculations

The December 21, 2026 comparisons used the solver at `9a86a4a` with
Python 3.12.3 and PyTorch 2.13.0 on CPU. The separate cylindrical
calculation used Python 3.13.12 and SciPy 1.18.0. The following times
are for planning reruns. Independent studies overlapped on this host.
Each worker used one BLAS and OpenMP thread.

| Workload | Workers | Elapsed |
|---|---:|---:|
| NBS, 36 complete height scans | 3 | 3 min 56 s |
| Georgia Tech dipole, 66 frequencies | 1 | 2 min 01 s |
| HF vertical, all height and soil variants | 3 | 4 min 54 s |
| Dipoles beside liquids, Antsolve on two meshes | 1 | 44 s |
| Independent calculation with and without the tank wall | 1 | 40 s |
| Ohio State loop, medium mesh, three loads | 1 | 9 min 00 s |
| Cambridge, 15 frequencies, both cylindrical solutions | 1 | 2 s |
| Hynes and Vaughan, 93 disk calculations | 1 | 2 min 16 s |

The costs exclude initial paper and data retrieval, plot extraction and
separate sensitivity runs. The Ohio State study needs several further
solves to reproduce the fine meshes and conductance checks.
