# What happens on the ladder line at 7.1 MHz?

Covering the two wires slows the wave by **2.98%** and reduces the
real part of the differential characteristic impedance by **13.96 Ω**.
The [finite calculation](study.py) infers both from standing waves.
The [transverse calculation](../../../docs/line-parameters.md) solves
the fields on a uniform cross section.

| Pair | Speed, million m/s | Differential impedance, Ω |
|---|---:|---:|
| Bare, finite | 299.799933 | 469.07092 − j0.00131 |
| Bare, transverse | 299.800000 | 469.06961 |
| Covered, finite | 290.875305 | 455.10634 + j0.04618 |
| Covered, transverse | 290.875336 | 455.10600 + j0.04743 |
| Change, finite | −8.924629 | −13.96459 + j0.04749 |
| Change, transverse | −8.924664 | −13.96361 + j0.04743 |

The differences between predicted **changes** are 0.00040% for speed
and 0.00701% for complex impedance. The extra digits show numerical
differences on one idealized cross section. They cannot establish the
accuracy of a physical installation or the feed impedance of the
complete antenna.

## What the comparison measures

Use the bottom 40 mm drive and two 5 mm bends of the
[routed doublet](../../../examples/feeder_clearance.py). Extend the two
parallel legs to open rims. Both conductors are perfect metal of radius
1 mm with centres 50 mm apart. The jacket follows the whole path,
including the launch. Its outer radius is 1.5 mm and its relative
permittivity is $2.3-j0.01$.

Fit waves to the interior metal currents on the 20 and 26 m lines.
The same reciprocal launch on both lets us recover the impedance
without measuring voltage across an assumed reference plane.
[The derivation](method.md) explains why the two lengths matter.
[The protocol](protocol.md) fixed the cases and comparison criteria
before the first finite or transverse run.

## What moved under refinement?

The [results](results.csv) include five other combinations of line
length and fitting window. Each mesh check returns to the 20 and
26 m pair with a 2 m inset at each end. Changes below are relative
to the primary finite result in parts per million.

| Control | Bare speed | Bare impedance | Covered speed | Covered impedance |
|---|---:|---:|---:|---:|
| Include 35 m line or move inset to 4 m, largest change | 1.78 | 1.18 | 1.85 | 1.44 |
| Double axial panel counts | 1.73 | 2.63 | 1.89 | 3.02 |
| Raise highest angular order from 1 to 2 | <0.001 | 0.020 | 0.020 | 0.040 |
| Raise integration order from 8 to 10 | <0.001 | 0.0012 | <0.001 | 0.0012 |

Subtracting matched bare and coated runs reduced the sensitivity.
The inferred change moved by at most 31 m/s and 0.141 mΩ across all
controls. These are empirical variations. They do not bound the
modelling error. The largest relative RMS residual of the current
fit was 0.00180%, the common current fraction stayed below
$1.1\times10^{-13}$, and the two-by-two amplitude matrix had condition
number below 2.9. All [comparison criteria](protocol.md) passed.

The attenuation fit is more sensitive to the ends. The primary bare
line already gives an apparent 0.134 µNp/m against zero for an infinite
bare pair. The coated fit gives 16.111 µNp/m. Their difference of
15.978 µNp/m is close to the transverse 15.982 µNp/m. Subtraction
does not guarantee removal of end effects.

## An infinite pair with the same cross section

The [transverse solver](../../../docs/line-parameters.md) represents
the uniform line in the quasi-TEM approximation. Its bare result is
analytic. For the coating a supplementary
[full Maxwell calculation](modes.csv) gives a phase constant of
0.153366795 rad/m and reaction impedance of 455.10452 + j0.04743 Ω.
The transverse result differs by 0.05 parts per million in phase and
3.3 parts per million in impedance. The [mode calculation](mode.py)
uses the same current normalization as the finite-line extraction.

## Reproduce

The first command checks the saved finite comparisons using only the
standard library. The others use the project environment with one
numerical thread. The final, optional command also needs SciPy.

~~~sh
python -S -m experiments.sleeve.line.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.sleeve.line.test_line
python -m experiments.sleeve.line.study
out=$(mktemp -d)
python -m experiments.sleeve.line.study --controls --output "$out/results.csv"
python -S -m experiments.sleeve.line.check "$out/results.csv"
python -m experiments.sleeve.line.mode --output "$out/modes.csv"
~~~
