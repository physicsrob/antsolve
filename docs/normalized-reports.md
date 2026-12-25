# Gain and power in NEC-2 reports

For a voltage-driven antenna the fourth integer on an angular `RP`
request has four decimal digits, `XNDA`. Choose the gain columns and
the component to normalize independently. For example, `1110` prints
vertical and horizontal directive gains and normalizes the major-axis
directive gain.

| Digit | Zero | Other values |
| --- | --- | --- |
| X | Major and minor axes | Vertical and horizontal components |
| N | No normalized table | 1 major, 2 minor, 3 vertical, 4 horizontal, 5 total |
| D | Power gain | Directive gain |
| A | No average | Average power gain. Only 2 suppresses the individual sample rows. |

Averaging requires more than one sample and a nonzero step in **both**
θ and φ. A single cut disables averaging and retains the sample rows.
For the first observation, set `pattern = result.observations[0].pattern`.
The average `pattern.average_gain` always uses linear power gain,
including on a directive grid.

For a normalized table, give the reference in dB in F6. Antsolve uses
that value if its magnitude exceeds 10⁻²⁰. Otherwise it uses the peak
of the selected component at each frequency. Read `pattern.normalization_db`
for the reference and `pattern.normalized_db` for the gains after
subtraction. Antsolve rejects normalized grids that would lose points
at the horizon or exceed the [storage limit](backend.md#current-scope).

NEC prints normalized samples in three columns, filling each from top
to bottom. Each 29-character sample gives θ and φ in degrees followed
by the gain in dB, all to two decimal places.

## Signed power

**Check the signs before trusting 100% efficiency.** Input power
sums each voltage port's signed contribution, ½ Re(V I*). The report
subtracts network and structure losses to obtain radiated power and
prints 100 times the ratio of radiated to input power as efficiency.
Equal negative powers therefore print 100%.

Power gain uses input power in the denominator. Directive gain uses
radiated power. Antsolve rejects a zero or nonfinite denominator.
A linear gain below 10⁻²⁰, including a negative value, prints as
**−999.99 dB**. Complex fields remain available.

On a passive antenna above soil, integrate both polarizations over
the upper hemisphere. The outward power must be between zero and the
accepted input power less passive losses. Use
[`diagnostics.pattern_power(result)`](diagnostics.md#integrate-a-deck-pattern)
for a complete pattern, or [`air_power`](design.md#check-the-numerical-result-separately)
for a Python design. Active circuits change the budget.

Consider two parallel, unloaded 0.5 m wires in free space, each of
radius 1 mm, with axes 3 mm apart. Feed their centers with +1 V and
−1 V at 80 MHz. In compatibility mode with `EK`, changing the
segmentation of the second wire gives these results.

| Segments | Input power | Listed radiated power | Efficiency |
| --- | ---: | ---: | ---: |
| 7 and 9 | −3.9961 × 10⁻⁸ W | −3.9961 × 10⁻⁸ W | 100.00% |
| 7 and 7 | 1.9043 × 10⁻¹⁰ W | 1.9043 × 10⁻¹⁰ W | 100.00% |

Changing the mesh reverses the sign of input power. A passive pair cannot
supply power to the sources. Investigate the discretization before
interpreting either gain.

## Weak polarization components

The minor-axis gain of an almost linearly polarized field can be
sensitive to roundoff. Normalization subtracts the reference even
from the −999.99 dB floor. In one [unresolved historical comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/normalized-reports.md#limitations),
both programs printed a reference of −186.49 dB. At one angle NEC-2
gave −3.01 dB after normalization while the Antsolve version under
test reached the floor and gave −813.50 dB. The comparison retained
the 0.02 dB tolerance for every normalized value.
