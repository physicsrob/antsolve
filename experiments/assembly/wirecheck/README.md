# Independent checks on circular wires

A pair of parallel wires can radiate very little while drawing a large
reactive current. Swapping unequal arms of a doublet can reverse the
common current without changing the feed impedance. The energy check
can pass even when coupling to a metal support is missing. These fixtures
check each effect directly.

The [protocol](protocol.md) fixes the excitations, phase conventions,
error floors and decisions. The calculations here use no installed solver
code. They model open, perfectly conducting cylindrical sheets driven by
an electric field over intact metal. They do not model a physical break
in a wire, a shield, contact with the support or conductor loss.

## Two wires 0.2 mm apart

The [control](pair-control.csv) at 1.8 GHz reproduces the
[earlier circular solution](../../joint/wire_modes/README.md) using its
[global Fourier–Bessel formulation](../../physics/coupled/method.md).
The axial basis spans the full length and captures the rim behavior.
The reactions use an axial Fourier transform and angular addition
formulas. This gives an independent check on a panel implementation.

| Drive in volts | First port admittance in mS | Spacing derivative in S/m | Accepted power in µW |
| --- | ---: | ---: | ---: |
| (1, 1) | 0.16342 + j2.46255 | 0.02729 + j0.21567 | 163.42 |
| (1, −1) | 0.00103 + j17.59232 | 0.00063 − j41.13559 | 1.03 |

The opposite drives accept about 1/158 of the power of the equal drives.
Their admittance changes almost 190 times as fast with separation. [The held-out
prediction](pair-reserved.csv) uses a 0.34 mm gap and adds a complex
drive mixture. Each record contains the signed port currents in A and
their derivatives in A/m, oblique fields at the applied voltages, feed
work and radiation. Spacing here means center distance in metres. To
compare with the earlier derivative per diameter, multiply by 0.002 m.

Across both spacings, increasing the number of odd axial orders from
40 to 64 moves any current by at most 0.035% and its derivative by
0.065%. Increasing the angular cutoff from 10 to 14 moves the derivative
by at most 0.022%. A separate change of quadrature moves each tested
observable by less than 0.000001%. The [checks](test_wirecheck.py)
compare the analytic derivatives to finite differences and total
radiation to a physical-space integral. On a smaller solve, we compare
the full two-mode radiation form with the feed-work form, scaling each
mode by its own power. Omitting interference between wires makes the
opposite-drive radiation exceed accepted work by over 100 times.

## A doublet and its feed line

The [bare cases](doublet.csv) use the same geometry, current basis and
singular integration as the [bend study](../../bends/methods.md).
This controls dimensions and conventions. The two implementations could
share an error in a self interaction. The table shows the current half-sum C and
half-difference D at 8 m height for a 1 V peak drive at 7.1 MHz.

| Arm lengths in m | Impedance in Ω | C in µA | D in µA |
| --- | ---: | ---: | ---: |
| 10 / 10 | 357.79 − j932.74 | 0 | 180.23 − j1372.78 |
| 9 / 11 | 496.14 − j1065.34 | −23.07 + j412.59 | 180.60 − j1454.84 |
| 11 / 9 | 496.14 − j1065.34 | 23.07 − j412.59 | 180.60 − j1454.84 |

Both legs use +z as the positive direction, with the +y leg first.
Reversing the arm imbalance reverses C and preserves D. Doubling the
panel count from 98 to 196 moves impedance by at most 0.029%, individual
leg currents by 0.013% and the two-component field by 0.005%. We changed
the angular cutoff from 1 to 2 and the quadrature order from 8 to 10
separately. Each move is smaller than the axial change. Fields use a
positive real rescaling to one watt accepted by each configuration.

## A separate metal support

The [support calculation](support.md) changes the support basis and
integrates every reaction between the support and the wire separately.
It uses 64 global axial orders including both parities, with independent
hoop currents. We check the full residual after eliminating one body and
compute the impedance change both by subtraction and from the reaction of
the support current against the unloaded antenna.
The [tests](test_support.py) check both surfaces by direct quadrature,
the radiation interference term and the derivative of a solved hairpin
impedance under translation.

With a passive 12 m tube beside the feed line, the prescribed check
starts at 50 mm of surface clearance. The [first mesh](support-first.csv)
left four quantities unresolved. In particular, changing the angular
cutoff of the support moved the impedance change by 3.14% even though
the full feed impedance moved by only 0.0024%. The [refined
calculation](support.csv) adds another angular harmonic on the support
and uses 294 panels on the antenna. The last variations in these two
resolutions are independent.

| Clearance | Change in impedance in Ω | Relative magnitude | Derivative in Ω/m |
| --- | ---: | ---: | ---: |
| 50 mm | 0.05614 + j0.75271 | 0.07556% | −2.809 − j39.159 |
| 52.5 mm | 0.04965 + j0.66238 | 0.06649% | −2.391 − j33.296 |

At 50 mm each refinement moves the impedance difference by less than
0.081%, its derivative by less than 0.166% and the field difference
by less than 0.042%. The largest move in C is under 0.69 nA. All nine
reference quantities now satisfy their refinement budgets.
The analytic derivative of the magnitude ratio is −0.03930 per metre.
The single interior check agrees on the direction of change. This
one-sided result establishes neither monotonicity over the full interval
nor a clearance at which the change reaches 5%.

## Reproduce

From the repository root, replay the recorded comparisons with just Python.

~~~sh
python -m unittest experiments.assembly.wirecheck.test_records
python -m experiments.assembly.wirecheck.audit
python -m experiments.assembly.wirecheck.audit --reserved
python -m experiments.assembly.wirecheck.doublet_check
python -m experiments.assembly.wirecheck.doublet_check --support support-first.csv
python -m experiments.assembly.wirecheck.doublet_check --support
~~~

To regenerate the records, use Python with NumPy and SciPy and a C++17
compiler with OpenMP for the bend integrals. The optional cache keeps
expensive blocks keyed by geometry and implementation. Each numerical
check can read regenerated files via `--directory "$out"`.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest experiments.assembly.wirecheck.test_wirecheck experiments.assembly.wirecheck.test_support
python -m experiments.assembly.wirecheck.cylinders "$out"
python -m experiments.assembly.wirecheck.cylinders "$out" --reserved
python -m experiments.assembly.wirecheck.doublet "$out" --cache "$out/blocks"
python -m experiments.assembly.wirecheck.doublet "$out" --cache "$out/blocks" --gap 0.05 --first
python -m experiments.assembly.wirecheck.doublet "$out" --cache "$out/blocks" --gap 0.05
~~~
