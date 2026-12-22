# Common current on a pair of wires

At the same height on both wires, count **metal current upwards**
on each. For complex peak currents $I_1,I_2$, use
$C=(I_1+I_2)/2$ and $D=(I_1-I_2)/2$. The common current per wire is
$C$. The total metal current through a loop enclosing both is $2C$.
Taking magnitudes before adding would erase the cancellation that
a balanced line relies on.

| Question | Evidence | Limitation |
|---|---|---|
| Can the solvers recover a measured common current? | [Three bare rod pairs at 300 MHz](measurement.md). Mean absolute error in common magnitude over 15 cuts is 0.89 mA/V for NEC-2 and OpenNEC and 0.87 mA/V for Modern. | All three underestimate it at every cut. The [probe orientation](pickup.md) can matter as much as the apparent discrepancy on the short open pair. |
| Can we resolve the change from a wall next to an insulated feeder? | [Two copper doublets over soil at 7.1 MHz](installation.md). Modern and a separate calculation differ by 0.12% and 0.06% on the two profiles of the wall contribution. | A single height near the panel can differ by over 2%. Neither method represents a real connector, tuner or balun. |

The first comparison tests the **absolute response to a drive**
against an experiment. The second compares the **complex change**
when the same assembly gains a dielectric panel. Neither assumes
that the line carries only its lowest differential mode. Measurements
of the bare pairs cannot calibrate the coated pair beside the panel.

## Replay the evidence

From the checkout root, these checks use the Python standard library
and the committed raw data.

```sh
python -S -m unittest research.validation.ladder.test_rods research.validation.ladder.test_site
python -S -m research.validation.ladder.rod_check
python -S -m research.validation.ladder.site_check
```
