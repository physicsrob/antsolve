# When do the currents need more freedom?

**For 2 mm diameter tubes with a 0.2 mm air gap and opposite drives, three angular
harmonics changed the port admittance by 0.90% relative to the
unrestricted solution on the same 12-sided metal. The slope with spacing still
differed by 5.48% and local currents by 13.93%.** Even the unrestricted
12-sided solution missed the circular reference slope by 29%.

The [calculation](method.md) uses two open tubes, each 40 mm long.
The 1 V peak drives act along the central 4 mm at 1.8 GHz. We measure
the admittance $Y$ per conductor, its derivative with respect to axis
spacing and the axial currents around a ring halfway up one arm.

## A fixed mesh isolates the cost of restricting current

Hold every vertex and triangle fixed. Restrict the currents on both
tubes and solve again for each drive. The [saved results](faceted.csv)
give complex amplitudes. The table shows
percentage differences from the full 12-sided solution, relative to the
magnitude of the complex reference value or the RMS of the ring fluxes.
Each error includes phase.

| Order | Unknowns | Opposite, $Y$ | Slope | Ring | Equal, $Y$ | Slope | Ring |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 154 | 34.93% | 81.26% | 77.19% | 4.02% | 37.33% | 48.12% |
| 1 | 462 | 11.24% | 41.50% | 46.47% | 0.28% | 3.18% | 15.80% |
| 2 | 770 | 3.27% | 16.22% | 26.52% | 0.018% | 0.13% | 4.13% |
| 3 | 1,078 | 0.90% | 5.48% | 13.93% | 0.001% | 0.013% | 0.53% |
| 6 | 1,848 | Full | Full | Full | Full | Full | Full |

With opposite drives the nearest two sectors carry 3.32 times the mean
flux per sector in magnitude. With equal drives that ratio falls to 0.032.
The effect of an angular restriction depends on the excitation and the
observable. For an optimizer changing wire spacing, check the slope directly.

## A second comparison tests the full polygon

The [independent calculation](circular.csv) uses the
[circular cylinder solver](../../physics/coupled/method.md) with a smooth
cross section and independent global axial basis. With opposite drives
its admittance is $0.00103+j17.592$ mS. The slope per unit change of spacing
in diameters is $0.00127-j82.271$ mS. The unrestricted polygon results
below use all their edge currents. Each row uses the same 26 axial bands.

| Sides | Opposite, $Y$ (mS) | Difference | Slope difference | Equal, $Y$ difference | Slope difference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.00102 + j14.115 | 19.76% | 48.57% | 2.18% | 1.57% |
| 12 | 0.00102 + j15.720 | 10.64% | 29.08% | 1.13% | 0.87% |

On the circle, changing 40 to 64 axial orders while retaining 14 angular
harmonics moved the two admittances by at most 0.035% and slopes by
0.065%. Changing 10 to 14 angular harmonics with 64 axial orders moved
the slopes by at most 0.022%. The two polygons preserve the radius at
their vertices and the minimum air gap. Increasing the side count also
changes the metal contour and current resolution. The changes do not
bound the remaining error.

## Would more unknowns on each flat side fix it?

A [separate static calculation](method.md#a-separate-diagnostic-with-no-wire-ends)
isolates the contour error. Replace each finite conductor with an infinite
one and integrate the log potential directly on its polygon. With opposite
line charges, compare the capacitance slope with spacing to the exact
circular value. The minimum gap is still 0.2 mm.

| Sides | Static slope, one charge panel per side | Static slope, 24 panels per side | Finite pair, magnitude of $Y$ slope |
| ---: | ---: | ---: | ---: |
| 8 | 48.02% | 59.29% | 51.43% |
| 12 | 69.66% | 74.82% | 70.92% |

Each column uses its own circular reference. On the 12-sided polygon,
increasing from 16 to 24 charge panels per side moved the static result
by less than 0.003 percentage points. Increasing the number of sides to
256 with one panel on each gives 99.92% of the circular slope.

The infinite-line calculation cannot assign a specific fraction of
the finite antenna error to geometry. It does show how strongly the
shape of the gap matters even when charge has been resolved. For close
parallel wires, keep a [circular reference](../../physics/coupled/README.md)
and vary the contour separately from the allowed angular currents.

[Equations, checks and drive definitions](method.md) ·
[Static results](section.csv)

## Reproduce

The [study](study.py) uses NumPy, SciPy, PyTorch and a C++17 compiler.
The [comparison](compare.py) reads the saved results with the Python
standard library. Run from the repository root.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_modes
python -m experiments.joint.wire_modes.compare
python -m experiments.joint.wire_modes.study > /tmp/faceted.csv
python -m experiments.joint.wire_modes.study --reference > /tmp/circular.csv
python -m experiments.joint.wire_modes.section > /tmp/section.csv
~~~
