# Can a change of reference plane explain the feeder discrepancy?

Use the [Cambridge measured transmission matrices](../transitions/README.md)
of the first two conductors, first without and then with a third
terminated wire. Keep the original 11 frequencies, source direction,
pair definition and model runs. Include both recorded transmission
directions and the three [taper assumptions](../transitions/board.py).
This is a diagnostic after seeing the common-mode errors.

## A cancellation test requiring no calibration

Moving a reference plane on a matched, uncoupled port multiplies a
through wave by a complex scalar. Allow independent gain and delay
errors at every frequency on every port. Write
$H'_{ij}=r_i H_{ij} s_j$. Across any two rows and columns the products
$u=H_{11}H_{22}$ and $v=H_{12}H_{21}$ acquire **the same factor**.
Compare model and data without dividing by a weak cross channel. Use

$$d = \frac{|u_m v_d - v_m u_d|}
{\sqrt{|u_m|^2+|v_m|^2}\,\sqrt{|u_d|^2+|v_d|^2}}.$$

This lies between zero and one and vanishes if the products agree up to
scale. Compare the mean d on the two nominal wires, the same pair with
wire three present, then all nine row and column pairs of the three-wire
system. Report the forward-to-reciprocal distance on the same entries.
That difference is a consistency check. Shared measurement errors could
be considerably larger. The test has no free phase, delay or scale.

## Using the two-wire measurement as a check

If the two-wire experiment were perfectly symmetric before port errors,
its two diagonal entries would be equal, as would the two off-diagonal
entries. The data would then imply

$$r_1/r_2=\sqrt{H_{11}H_{12}/(H_{21}H_{22})},\quad
s_1/s_2=(H_{11}/H_{22})/(r_1/r_2).$$

Take the receive factor with nonnegative real part, which preserves
the stated relative polarity for small errors. Check the phases and
gain ratios. Apply those ratios to the first two rows and columns of
the **three-wire predictions**, independently in each direction.
Score mean absolute error of the complex received $c/d$ ratio. Include
the unchanged prediction, zero conversion, and the direct measured
two-wire ratio as controls. This conditional test assumes repeatable
channels and attributes *all* two-wire asymmetry to external factors.
It cannot distinguish source tilt from a displaced wire. Its output
does not replace the uncorrected solver results.
