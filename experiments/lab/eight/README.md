# Does the eight-inch reconstruction explain the plots?

**Eleven of forty points miss.** We used the dimensions printed next to
the [OSU measurements in Figures 8 and 9](../paper/README.md). Each
symbol gets its own direct field solution at its printed coordinate.
No length, feed, loss or calibration adjustment enters those solutions.

The model is a continuous, open-ended perfectly conducting tube, length
203.2 mm, radius 0.3175 mm. A lossless jacket of outer radius 1.8542 mm
and relative permittivity 2.3 reaches both tips. A 1 V peak impressed
field acts over the middle 2 mm. The drawing specifies the sizes and
permittivity. The tube, drive and perfect contact are modeling choices.

## The upper side of resonance is decisive

With $x=L/\lambda_0$, the first falling zero of $B$ is at 0.42263,
about 623.55 MHz. The marker nearest zero has centre $x=0.42909$,
about 633 MHz. The value of $B$ changes so quickly there that the
reading interval still overlaps the calculation.

| $x$ | Read $B$ (mS) | Direct $B$ (mS) | Model over the reading interval (mS) | Minimum miss (mS) |
| ---: | ---: | ---: | ---: | ---: |
| 0.42909 | +0.015 | −3.282 | −5.288 to −0.084 | 0 |
| 0.43954 | −3.453 | −5.961 | −6.467 to −4.682 | 1.117 |
| 0.45633 | −4.729 | −6.287 | −6.505 to −5.934 | 1.093 |
| 0.47604 | −4.288 | −5.209 | −5.623 to −4.807 | 0.407 |

For each point allow the whole horizontal interval, ±0.00623 in $x$
and ±0.112 mS in $B$. For $G$ the corresponding values are ±0.00521
and ±0.119 mS. The model column already includes 0.05 mS extra on
each side plus 0.001 mS for the curve enclosure. These are separate
allowances for reading ink and checking a calculation. They leave
instrument and fabrication uncertainty unknown. The [complete
comparison](ordinates.csv) gives two misses among 16 conductance points
and nine among 24 susceptance points.

Even if all lengths may change together by ±10%, the near-zero reading
restricts the scale to a subset of **0.96855–1.00183**. To see why,
check the sign and magnitude of $B$ everywhere except within 0.001 of
the predicted zero. Only that small region could reach the near-zero
reading. Divide its endpoints by the opposite ends of the horizontal
reading interval. Map the *entire* enlarged interval into each higher
frequency box. The two final rows still miss by at least 0.478 and
0.359 mS. [Repeating this test](scale.csv) for each of the seven
[geometries](../delta/README.md) gives the same outcome. These choices
were made after observing the discrepancy. They discriminate between
explanations for the published curve without identifying its cause.

## Numerical checks

[The 40 direct solutions](predictions.csv) are independent of the
interpolation grid. To enclose a reading interval we combine 18
additional frequencies with the 16 original inch-dimension solutions
and use [piecewise cubic interpolation of impedance](../delta/curves.py).
The largest difference against the 40 direct admittances is 0.0154 mS.
Seven finer meshes, including both extremes of the printed frequency
range, change complex admittance by at most 0.00032 mS. Radiated and
accepted power differ by at most 6.2 parts per million over the 47
checks. The numerical allowances are empirical, with no guarantee
between samples.

The field calculations use the solver convention 299.8 Mm/s. The
historical graphs are displayed using 299.792458 Mm/s. At the first
crossing the convention changes the MHz value by 0.016 MHz. The
comparison itself works in $x$. No conductance and susceptance dots from
different horizontal coordinates are combined into a measured impedance.

Run `python -S -m experiments.lab.eight.check` from the repository
root to replay all comparisons without a solver. Use
`python -m experiments.lab.eight.measure fresh.csv` with the
research environment for new solutions. The study writes a new file
and refuses to overwrite an existing one.
