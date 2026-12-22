# What goes wrong with a finite ground plane?

On the four longest rods in Simon Mann's experiment the average
resistance discrepancy is **33.2 Ω** with an infinite conducting plane.
Replacing the plane by a disk with the area of the real sheet reduces it
to **3.9 Ω**. On the shortest six rods that same substitution makes the
error larger. The evidence supports a large screen effect and also
shows where the circular approximation needs checking.

## What was measured

[University of York, Mann (1993), Section 2.5, Fig. 2.13](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=95)
describes a 6.35 mm diameter monopole in the middle of a 1.22 m square
aluminium sheet. The BNC bulkhead sits below the sheet. The analyzer
was calibrated at the base using open, short and matched loads.
[Table 2.3, printed p. 85](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
gives measured resonant frequency and resistance for twelve lengths.
The rods were cut to within 1 mm. We use only the measured columns
in [table.csv](table.csv).

Mann doubles the physical monopole impedance to report an equivalent
dipole. Keep that factor on **every** result, even when the sheet is
too small for an ideal image. A second doubling or using the 38 Ω
entry as a physical monopole resistance would change the conclusion.

## One variable to test

At each **measured** frequency compare the resistance and the residual
reactance. We are conditioning on the published frequency. This
experiment does not predict resonance frequency independently. We knew
both the data and the author's explanation of the finite-plane effect.

The [research calculation](predict.py) uses the
[finite-element disk model](../../../experiments/lab/screen/disk.py)
with a perfect rod, a zero-thickness perfect screen, a shielded feed,
and either an infinite plane or a circular screen. No gain adjustment
or electrical-length fit enters. For the nominal disk use radius
$1.22/\sqrt{\pi}$ m to preserve area. The actual coax geometry is
incomplete. Continue the 3.175 mm rod radius into a flush pin and set
the wall radius to $a\exp(50\sqrt{\epsilon_r}/60)$ for an approximately
50 Ω line with air filling. The real connector and its transition to
the rod are unresolved.

| Rod length | Measured MHz | Measured R | Infinite R | Equal-area R | Equal-area X |
|---:|---:|---:|---:|---:|---:|
| 74 mm | 886.73 | 64.30 | 65.5 | 68.9 | −11.5 |
| 109 mm | 622.00 | 67.84 | 70.1 | 66.9 | −0.2 |
| 151 mm | 451.87 | 66.62 | 69.4 | 77.7 | −2.1 |
| 192 mm | 363.13 | 70.26 | 73.3 | 63.0 | +2.6 |
| 243 mm | 284.06 | 70.95 | 69.5 | 74.8 | −20.8 |
| 295 mm | 238.89 | 78.11 | 73.7 | 94.5 | +7.2 |
| 346 mm | 199.74 | 78.21 | 68.1 | 71.8 | +8.8 |
| 398 mm | 171.85 | 59.86 | 65.2 | 54.0 | −4.8 |
| 499 mm | 139.25 | 46.12 | 68.0 | 45.4 | −6.8 |
| 601 mm | 117.76 | 39.01 | 71.7 | 43.5 | −3.8 |
| 702 mm | 102.64 | 39.05 | 75.8 | 43.5 | +1.4 |
| 803 mm | 91.22 | 38.17 | 79.8 | 44.1 | +7.0 |

All impedances are equivalent dipole ohms. [The 96 calculations](predictions.csv)
include controls. The mean absolute resistance discrepancy across **all
twelve** is 13.62 Ω for the infinite plane and 5.99 Ω for the equal-area
disk. Grouping the rods after inspecting the source highlights two
regimes. Mann notes the difficulty of using rods longer than 300 mm
to check infinite-plane predictions.

| Length range | Infinite mean absolute R error | Equal-area mean absolute R error |
|---|---:|---:|
| 74–295 mm | 2.52 Ω | 7.34 Ω |
| 499–803 mm | 33.22 Ω | 3.88 Ω |

Within the equal-area model, mesh refinement changes complex impedance
by at most 0.003 Ω. Replacing the aperture by a PTFE-filled line
(εᵣ = 2.1) with the same nominal impedance moves it by up to 1.10 Ω.
Varying the rods by ±1 mm moves it by up to 6.47 Ω. Switching to an
inscribed or circumscribed disk moves it by up to 18.46 or 28.13 Ω
respectively. These are separate perturbations. The disks give no
mathematical bounds on a square's response.

A square rim has several distances from the source. A circular rim has
one. Coherent edge reflections are a plausible reason why matching
the area alone can fail. The high 94.5 Ω prediction at 295 mm and
the −20.8 Ω reactance at 243 mm are especially useful tests of this
explanation. The [square-sheet calculation](../square/README.md) now
resolves the measured outline and the contact around the tube. It
uses a voltage band at the base. The [coaxial feed](../coaxial/README.md)
is available separately on a disk.

## A second use for this apparatus

Mann also measured the same kind of monopole **with and without a
nylon sleeve at the base**. [Section 4.6.2 and Table 4.4](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=198)
specify 50 mm of sleeve, 25 mm outer diameter and the nominal rod
lengths. [Figs. 4.21–24](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=200)
report the phase of the added parallel impedance and the parasitic
capacitance. Reconstruct the difference in input admittances, then
$\Delta C = \mathrm{Im}(Y_\mathrm{on}-Y_\mathrm{off})/(2\pi f)$.
The approximately 1 pF monopole value becomes 0.5 pF for an equivalent
dipole. [Table 4.5](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=206)
is an application of the capacitance model. Do not count it as another
measurement. We lack a measured permittivity, annular clearance and
exact connector dimensions. Use the low-frequency scale and trend
as a check on partial coverage. Keep the finite sheet in the model.

## Reproduce

Use the checkout with project dependencies and SciPy. The smoke check
reports the area and infinite calculations for the longest rod.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.york.predict --smoke
python -m research.validation.york.predict
~~~
