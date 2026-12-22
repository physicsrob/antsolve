# Would the longer Yagi be worth it?

The National Bureau of Standards measured six Yagis at 400 MHz. Start
with the two shortest. The distance from reflector to last director
doubles from about 30 to 60 cm. The five-element design also changes
the length of the first director. If you want more forward gain, the
range and Antsolve give the same advice. If you want a better
front-to-back ratio, the model picks the wrong antenna.

| Quantity | 3 elements | 5 elements | Change |
|---|---:|---:|---:|
| Gain relative to the folded dipole, NBS | 7.1 dB | 9.2 dB | +2.1 dB |
| Same comparison, Antsolve | 6.70 dB | 8.93 dB | +2.24 dB |
| Front-to-back ratio, NBS | 8 dB | 15 dB | +7 dB |
| Same comparison, Antsolve | 14.94 dB | 14.17 dB | −0.77 dB |

Changes are calculated before rounding. The front-to-back ratio compares
the forward direction with **180°**. The [14-element redesign](../../../docs/yagi.md)
compares forward gain with the largest lobe anywhere in the rear half
of a horizontal cut. [All six measured patterns](sector.md) let us
check that question separately.

## What was measured

Peter P. Viezbicke, [*Yagi Antenna Design*, NBS TN 688, Table 1](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17)
gives parasitic element lengths, spacings and gains. See also
[the three-element pattern](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=22),
[the five-element pattern](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=23)
and [the author's description in Section 3.6](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=26).
We use the author's numbers for the patterns. We associate them with
the table by element count and boom length. The report does not specify
every dimension of the feed or give a complete construction record for
each pattern.

The [range comparison](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11)
used matched antennas and a matched folded dipole at the same height.
NBS estimated 0.2 dB repeatability and 0.5 dB accuracy for gain. It
gives no corresponding tolerance for the front-to-back ratio. We have
no reason to treat the gain errors as independent. See the
[reconstruction assumptions](../../../benchmarks/nbs/README.md) and
[all six comparisons](../../../compatibility/validation/nbs.md).
All six calculated gains are low. Their ordering matches the measurements.

## Is the reversal sensitive to the mesh or driver?

We computed two directions of the power pattern for each
[three-element](../../../benchmarks/nbs/free/yagi_03.nec) and
[five-element](../../../benchmarks/nbs/free/yagi_05.nec) design.
The difference in forward gain in dBi is also the difference in gain
relative to a common reference. The reference cancels. We make no
assumption that either feed matches 50 Ω.

| Antsolve model | Change in forward gain | Change in gain at 180° | Change in front-to-back ratio |
|---|---:|---:|---:|
| Original decks | +2.237 dB | +3.007 dB | −0.770 dB |
| Every interval halved | +2.237 dB | +3.010 dB | −0.772 dB |
| Fold spacing 0.015λ | +2.245 dB | +3.044 dB | −0.799 dB |
| Fold spacing 0.040λ | +2.219 dB | +2.959 dB | −0.740 dB |
| Fold length 0.47λ | +2.239 dB | +3.247 dB | −1.008 dB |

The original folded driver has two 0.5λ arms 0.025λ apart. Each
variant changes one thing in both antennas. The dimensional variants
come from the [earlier sensitivity study](../../../experiments/reference/nbs.py).
We ran the new controls after seeing the discrepancy.

Antsolve warns about the close parallel wires of the folded driver at
the original and smaller spacings. Refining along a wire leaves the
assumption of uniform current around it intact. The wider spacing
also gives the opposite ranking to the range. These controls leave
out the supports, matching hardware and range environment. We have
no evidence assigning the discrepancy to any one of them.

## Reproduce

The [stored results](change.csv) use the ordinary Antsolve deck solver.
From the full checkout, run the following commands with the project
Python environment. The first computes ten patterns and writes a CSV
to standard output. The second checks the stored records including the
two nominal results against the earlier full angular sweeps.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.yagi.change
python -S -m research.validation.check
~~~

The offline check also compares the [figure](../../../docs/figures/yagi-comparison.svg)
with the two decks and the recorded results. To draw it again, use
`python -S -m research.validation.yagi.figure --write`.
