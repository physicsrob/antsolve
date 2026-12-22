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

## Results at the 11 frequencies

| Comparison | Two wires | Pair in three | All pairs in three |
|---|---:|---:|---:|
| Forward vs reciprocal measurement | 0.00277 | 0.00501 | 0.00571 |
| Air vs forward | 0.19229 | 0.16185 | 0.18063 |
| Half taper vs forward | 0.18059 | 0.15525 | 0.17013 |
| Full taper vs forward | 0.19118 | 0.16050 | 0.18065 |

Independent matched-port gains and reference planes cannot account for
the differences. Excluding 50 MHz, the half-taper distance over all
three-wire pairs remains 0.11742 against a forward-to-reciprocal
distance of 0.00441.

The two-wire symmetry assumption gives relative corrections up to
1.10 dB and 2.33° forward, 1.09 dB and 2.56° reciprocal. The table
gives the mean absolute error of the complex three-wire ratio $c/d$.

| Prediction | Forward | Forward with correction | Reciprocal | Reciprocal with correction |
|---|---:|---:|---:|---:|
| Air | 0.02947 | 0.02749 | 0.02895 | 0.02649 |
| Half taper | 0.02761 | 0.02519 | 0.02717 | 0.02415 |
| Full taper | 0.02846 | 0.02620 | 0.02808 | 0.02529 |
| Zero conversion | 0.02345 | — | 0.02402 | — |
| Measured two-wire ratio | 0.02017 | — | 0.02168 | — |

Even after the corrections, all three predictions do worse than
assuming zero conversion. Before using this result to judge a current
model, check whether the paths really came from one fixed network.

## Does the same port reflect the same wave?

[Schaich et al., Fig. 2 and accompanying text](https://arxiv.org/pdf/2103.10821#page=13)
describe connecting two ports to a network analyzer and terminating the
others in 50 Ω. This gives a useful control. Hold one analyzer connection
fixed and compare its complex reflection when the other cable goes to
each of the opposite ports. Use $S_{11}$ at the drive end and $S_{22}$
at the receive end of each file. If all replacement loads and the
analyzer are matched, an unchanged linear network gives the **same
reflection** every time.

For example, at 50 MHz on the two-wire line, the reflection at port 1
is $0.772-j0.100$ with port 3 connected and $0.414-j0.169$ with port 4.
The distance is 0.364. Any one predicted value misses at least one
reading by 0.182 or more. Forward and reverse transmissions within
a *single* connection can agree closely at the same time.

At each frequency take the largest complex distance between repeated
readings of the same port, considering both ends. The count above 0.05
describes the scale of the change. It is not an instrument specification.

| Wires | Frequencies with change over 0.05, solver grid | Same count, all samples below 1 GHz | Largest change |
|---|---:|---:|---:|
| Two | 3 of 11 | 38 of 102 | 0.364 |
| Three | 11 of 11 | 97 of 102 | 0.470 |

### Could the spare 50 Ω loads alone account for the changes?

Assume exactly calibrated analyzer ports and an unchanged passive,
reciprocal fixture. Leave the other terminations fixed so they are
part of that fixture. Drive the same input with a unit incident wave.
In connection A measure $g_A$ reflected and $t_A$ transmitted at
receiver 1. Let $b_A$ be the outgoing wave at the spare port 2 and
$\rho_2 b_A$ the returning wave. In B exchange receivers 1 and 2.
Write $r=\max(|\rho_1|,|\rho_2|)$. Conservation of energy gives

$$ (1-r^2)|b_A|^2 \leq 1-|g_A|^2-|t_A|^2 = E_A $$

and likewise for B. With incident vectors $a$ and outgoing vectors
$w=Sa$, reciprocity gives $a_A^T w_B=w_A^T a_B$. Expanding these
three ports gives $g_A-g_B=\rho_2 b_A t_B-\rho_1 b_B t_A$.
It follows that

$$r\ \geq\ \frac{|g_A-g_B|}{\sqrt{|g_A-g_B|^2+
  (|t_A|\sqrt{E_B}+|t_B|\sqrt{E_A})^2}}.$$

This bound allows arbitrary dissipation and radiation. At port 1
and 50 MHz in the two-wire example, explaining the change solely by
the spare load would require a reflection magnitude of at least **0.643**.
Over the 102 frequencies, the median of the strongest bound at each
frequency is 0.068 on two wires and 0.422 on three. These are conditional
lower bounds. No load impedance was measured in this analysis.

In particular, subtracting responses from separate connections gives a
**synthesized** imbalance. It is useful for testing a model of this
experiment. It does not independently establish the error in common
current on a radiating feeder. Moving cables, other return paths,
changes to additional loads and calibration errors all remain possible.
A simultaneous multiport measurement with fixed cables would remove
this particular ambiguity.

## Replay

The first two commands use the included transmission tables. The last
one uses all original Touchstone reflections, checked against the
[measurement manifest](../modes/files.csv). See [the archive
instructions](../modes/README.md#reproduce) for acquisition and
[Schaich et al., CAM.65674](https://doi.org/10.17863/CAM.65674) for the
original measurements under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The comparisons and lower bounds are our calculations.

```sh
python -m unittest research.validation.reconstruction.test_launch
python -m research.validation.reconstruction.launch
python -m research.validation.reconstruction.connections .build/cambridge-modes
```
