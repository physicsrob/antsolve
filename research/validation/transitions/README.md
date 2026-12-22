# What reaches the other end of a two-wire line?

A [metal-current measurement](../../../docs/feeder-site.md#read-the-currents-on-both-wires)
asks how much current flows in the same direction on each wire at a
specified height. A network analyzer measures waves at its cable
connectors. Launchers at the wire ends can change both the amplitude
and phase between those locations.

## Conversion at the Cambridge receivers

[The apparatus](../modes/README.md#the-experiment) has 500 mm wires.
Each ends on a separate tapered board at **both** ends. Drive the
first two inputs oppositely with equal incident power. Keep the other
ports matched in 50 Ω. Add a third wire on one side, again with both
its ports terminated. This gives a controlled asymmetry. No wire
in this experiment is a floating parasitic element.

We used Modern to calculate the full four- and six-port admittance
matrices of the [metal assembly](launch.py) in air. With currents
into the assembly, $S=(I+50Y)^{-1}(I-50Y)$. Take its transmission
block $H$ from source to receiver. Our [protocol](protocol.md)
fixes the board dimensions, taper approximation, assumed slot
bridges, wire representation and 11 frequencies. This is an open
test. We knew the published measurements and the earlier replay.

For received waves $y_1,y_2$ form $c=(y_1+y_2)/\sqrt2$ and
$d=(y_1-y_2)/\sqrt2$. Compare their complex ratio $c/d$ and the
fraction of **received pair power** in common mode,
$|c|^2/(|c|^2+|d|^2)$. Both cancel an overall complex gain or delay.
Power at any third output is excluded. The levels below use a sparse
subset of the [102-point replay](../modes/README.md), so their
medians differ.

## Data credit

[Measurements](measurements.csv) adapted from Tobias Schaich,
Daniel Molnar, Anas Al Rawi and Mike Payne,
[Cambridge CAM.65674](https://doi.org/10.17863/CAM.65674),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
We selected indices 0, 10, …, 100, converted the S₂₁ and S₁₂ paths
from dB and degrees to complex linear values and put receivers in
rows. Each reverse measurement estimates the same transmission
path by reciprocity. The combinations of drives, model and scores
are ours.
