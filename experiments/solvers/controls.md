# EK and KH on a shared deck

**Keep these controls attached to the calculation through field measurement.** A small dipole can have identical currents and input impedance at two `KH` settings while its electric field at a distant observer differs. A test that reads only the feed row misses that error.

## Historical behavior

The [1996 Part III guide](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf) describes wire approximations on pp. 7–8 and the `EK` and `KH` cards on pp. 46 and 57. The [local source inventory](../../compatibility/models/sources.tsv) identifies that edition. We checked its descriptions against the [reconstructed 1981 listing](../../compatibility/printed/README.md) and [NEC2DX](../../compatibility/fortran/README.md).

| Operation | January 1981 `nec.f` | `nec2dx.f` | Effect |
| --- | --- | --- | --- |
| MAIN | 116–117, 188–198 | 190–191, 265–276 | Start a job with ordinary wires and a one-wavelength cutoff. A change requests matrix setup and closes the current declaration group. |
| CMWW | 1775–1826 | 1977–2028 | For the wire matrix, choose the extended treatment separately at each source endpoint and pass the observing wire radius into EFLD. |
| EFLD | 2589–2619 | 2854–2884 | Compare the separation to `KH` before choosing between the ordinary and extended kernels. |
| NEFLD | 5498–5557 | 6065–6124 | Apply the electric field calculation to each requested point using its [observation radius](../../docs/near-axis.md). |
| NHFLD | 6009–6032 | 6622–6650, 6687–6692 | Use HSFLD for direct magnetic fields. For `GN 2` NEC2DX instead takes a numerical curl of six electric samples. |

`EK` enables an approximation to the field of axial current spread uniformly around the wire circumference. Only `EK -1` disables it. The source also enables it for `EK 1`. The [endpoint rules](../../docs/wire-geometry.md#connections-and-ek) permit the extended terms at free ends and suitable straight connections. A bend, branching joint or sufficiently large radius step makes the adjacent ends use the ordinary endpoint terms. In the [bend](../../benchmarks/models/bend.nec), that affects the end of segment 10 and the start of 11. Other ends retain the extended terms. EKSCX still applies its correction to the segment integral.

`KH 0 0 0 0 5` sets the approximation range to five wavelengths. In EFLD, separation includes the observation radius in quadrature. Each direct or image path with separation **at least** the cutoff uses a current element at the source center. The listing says “more than” but the [code](../../antsolve/kernels/electric.py) uses the integrated branch only below the cutoff. The element has zero sine-current moment. The test at exactly one wavelength isolates this effect with a unit sine component. On the distant pair, `EK` cannot change the interaction between wires until `KH` is increased.

## Numerical controls

At 299.8 MHz the historical wavelength is 1 m. Use [two parallel wires](../../benchmarks/models/parallel_lines.nec) separated by 10 mm for the close pair. Use the seven-segment [guide dipole](../../benchmarks/guide/example1_free.nec) alone, then add an undriven copy 1.2 m away. Apply 1 V to the first wire's center. Sample `NE` and `NH` at x = 3, 603 and 1,203 mm with y = z = 3 mm. In the loaded cases put 12 Ω and 5 nH in series at the feed.

Each row compares a changed setting to the defaults with the same geometry and load. Matrix change is the Frobenius norm of the difference divided by the original norm. Impedance change is the magnitude of the complex difference. Field changes are the largest absolute complex component differences over the three points. The last column keeps the baseline current fixed and changes only the electric projection.

| Case | Setting | Relative matrix change | ΔZ, Ω | ΔE, V/m | ΔH, A/m | ΔE at fixed current, V/m |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Close | EK | 1.22e−3 | 0.05496 | 0.332 | 0.0469 | 0.0240 |
| Close, loaded | EK | 1.22e−3 | 0.05496 | 0.0539 | 0.00602 | 0.00849 |
| Distant | KH = 5 | 1.69e−6 | 0.00616 | 3.46e−4 | 5.39e−5 | 5.71e−4 |
| Distant, loaded | KH = 5 | 1.69e−6 | 0.00616 | 2.95e−4 | 4.60e−5 | 4.91e−4 |
| Single | KH = 5 | 0 | 0 | 5.59e−4 | 0 | 5.59e−4 |
| Single, loaded | KH = 5 | 0 | 0 | 4.82e−4 | 0 | 4.82e−4 |
| Distant | EK and KH = 5 | 9.17e−5 | 0.02381 | 5.22e−4 | 7.35e−5 | 5.72e−4 |
| Distant, loaded | EK and KH = 5 | 9.17e−5 | 0.02381 | 4.30e−4 | 6.10e−5 | 4.92e−4 |

At fixed currents the direct magnetic field was unchanged in all eight rows. The solved magnetic field changed whenever the matrix changed. The same series load adds the same impedance to both feed calculations, preserving their difference. It changes the current and hence the fields.

## Card order and solver choice

In the [card-order probes](../../compatibility/sequences/__init__.py), substitute the default value **in place** so the card still closes a group and requests setup. All 12 active `EK` actions in six programs changed currents or fields. None of 21 active `KH` actions in nine programs changed them above 10⁻¹² in the respective units. Those dipoles and electric probes already fit inside the original cutoff. One program uses both controls.

* In `load_EK` and `load_KH`, the intervening switch ends the first load group. Only the 10 Ω load at segment 15 remains active. In `pending_loads`, the first two actions see only 5 Ω at segment 5. The `KH` restart activates both loads. Deleting the card can change the circuit even when no wire pair crosses its cutoff.
* Validate the resolved state at each scheduled action. A switch restored to the defaults before execution or discarded at `EN` needs no special numerical support. Retain any scheduled rebuild. [Saved-system restarts](../../docs/ngf.md#restart-behavior) have separate rules.
* A [saved calculation](checkpoints.md) carries the selected kernel and cutoff. A later `GF` can override either independently. Native restarts retain the [historical conventions](../../docs/ngf.md#restart-behavior).

## Integrated wire calculation

The [earlier extended kernel](validation/README.md#one-step-away-from-the-source) gave a 17.31% transfer discrepancy on a 2 to 1 mm radius step. Antsolve uses a reciprocal surface correction. The new [load and exchange study](default/README.md#radius-steps-and-small-loops) repeats this control.

Antsolve uses full wire integration when `KH` is omitted. An explicit `KH`, including a value of 1, selects the historical current element at and beyond the entered range. For the local wire potential, `EK` adds fourth-order transverse terms. The observation kernels retain the extended electric-field controls. Keep the solver fixed when comparing `EK` settings.

The [receiving rule](../../antsolve/solvers/integrals/windows.py) cuts a panel at each intersection with a cutoff sphere. On the distant pair above, a 1.204-wavelength sphere cuts through a receiving interval. Here are the Antsolve feed measurements for the unloaded pair at 299.8 MHz. These two straight wires are well outside the range of the transverse correction to each other. On either wire the ring interaction is coaxial. In this case `EK` leaves the feed impedance unchanged.

| Setting | Input impedance, Ω |
| --- | ---: |
| Omitted `KH` or `KH = 5` | 81.437626 + j52.372551 |
| `KH = 1` | 81.438739 + j52.373596 |
| `KH = 1.204` | 81.440595 + j52.375351 |
| `EK` | 81.437626 + j52.372551 |
| `EK` and `KH = 1.204` | 81.440595 + j52.375351 |

In the earlier line calculation at the crossing, changing Gauss order from 12 to 32 changed the ordinary matrix by 4.71 × 10⁻¹⁸ in relative norm and the extended matrix by 2.47 × 10⁻¹⁵. The [combined controls](../../tests/test_solver_combinations.py) use a loaded elbow with different leg radii, a plane wave, an active `KH` and either a screen or Sommerfeld ground. A separate field integral places the `EK` radius boundary from the wire angle and samples the field at order 28. Matrix and current errors stay below 5 × 10⁻¹⁰ in relative norm.

## Reproduce

Run the [tests](../../tests/test_solver_controls.py) and [measurements](controls.py) from a checkout with CPU PyTorch and NumPy. The final command also requires the local pinned Fortran builds.

```sh
python -m unittest tests.test_solver_controls tests.test_solver_combinations
python -m experiments.solvers.controls
ANTSOLVE_NATIVE=.build python -m experiments.solvers.controls --native
```

The 14 distinct input variants passed the [listing comparator](../../compatibility/acceptance/compare.py) in both historical profiles, 28 of 28 comparisons. The unrounded differences above come from the Python NEC-2 path. These are focused regression controls. Their agreement with the two Fortran builds does not establish physical accuracy or independent qualification.
