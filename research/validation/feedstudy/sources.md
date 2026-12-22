# Which readings can be checked independently?

The experiment is S. Bhattacharya, S. A. Long and D. R. Wilton,
[IEEE Transactions on Antennas and Propagation 35 (1987), 756–762](https://doi.org/10.1109/TAP.1987.1144172).
We could not verify the original connector drawing or raw measurements.
We preserved the [sixteen existing readings](../../../compatibility/validation/evidence/box.csv)
from G. J. Burke, *NEC–5 Validation Manual* (2019), printed pp. 30–33,
figs. 3.1.3 and 3.1.4. His replot labels the red curves as measured.
The [existing extractor](../../../compatibility/validation/box_points.py)
calibrates four axes in the supplied PDF and selects graph vertices
within 0.5 MHz of each station.

On re-extracting the measurements and the four additional transcription
checks, the largest horizontal offset from a nominal frequency is below
0.207 MHz. At 1,140 MHz the four offsets are −0.081, −0.116, +0.016
and −0.041 MHz in order of center G, center B, offset G and offset B.
These are coordinates on the redrawn graph. They provide no estimate
of the original analyzer frequency error.

A second transcription appears in Carlos R. Molina T,
[*Numerical Electromagnetic Models of Cube-Shaped Boxes*](https://upload.wikimedia.org/wikipedia/commons/0/04/Numerical_electromagnetic_models_of_cube-shaped_boxes_an_initial_investigation_for_near-field_prediction_of_HF_shipboard_environments_%28IA_numericalelectro00moli%29.pdf#page=31),
Naval Postgraduate School, NPS-62-88-006 (December 1987),
Table 1, p. 13. We used the columns for center and 5.15 cm displacement
in mS. These are his readings of the earlier experiment. Ignore his
simulation tables and his own rounded mounting positions.
The PDF SHA-256 is
`c8c3e87b010a70fc7bf0b98e8fa83ab19baafb7935994454ab98ae0074160540`.

[readings.csv](readings.csv) keeps **every** frequency where all four
Burke traces have vertices and Molina tabulates the two positions.
The points at 1,000 and 1,050 MHz lack common vertices. The points at
1,150 and 1,225 MHz would require interpolation. Of the four retained
frequencies only 1,200 MHz also occurs in the original comparison.
Run the last command below to verify the Burke columns on the exact
edition supplied. Read Molina's four columns directly in Table 1.
These readings concern the same test. They provide a check on reading
precision and no additional independent validation of the solver.

~~~sh
pdftoppm -png -f 31 -l 31 -singlefile -scale-to 1400 molina.pdf table1
python -S -m research.validation.feedstudy.check --pdf "$PDF"
~~~

There is also a disagreement about the ground plane. We keep Burke's
780 mm square. [Kevin Paul Murray’s 1993 Liverpool thesis, §5.4.3](https://livrepository.liverpool.ac.uk/3175112/1/DX180633.pdf#page=150)
reports a 1,050 mm square. We test this dimension separately.
Neither source determines the connector used in the model.

The distinction between cable calibration and the surface of the
test piece matters. In a separate experiment, [Jeuland et al. (1997),
§IV and Fig. 3](https://www.academia.edu/2589121/Numerical_and_experimental_processes_for_the_analysis_of_a_wire_antenna_mounted_on_a_metallic_body)
calibrated first at the cable output, then used an open ending flush
with the metal plate to establish the remaining electrical distance.
That procedure illustrates what extra information a correction would
require. We have no such correction for the box data.

## Mapping a pair of loads through a passive connector

For background on the reflection distance under a lossless two-port see
[Allen and Healy, §4.8](https://library2.msri.org/books/Book46/files/01allen.pdf#page=20).
For a passive, possibly lossy, linear two-port terminated by reflection
`z`, the input reflection is

$$
f(z)=S_{11}+\frac{S_{12} S_{21} z}{1-S_{22}z}.
$$

With positive real reference impedances this maps the open unit disk
into itself or to a fixed boundary point. To see this, set the incident
amplitude at port 1 to one. Passivity then requires
$1-|f(z)|^2\ge(1-|z|^2)|b_2|^2$ for the outgoing amplitude $b_2$ at
port 2. Also $|S_{22}|\le1$, so there are no poles in the open disk.
Move the first load and its image to the origin with the map
$T_w(z)=(z-w)/(1-\bar w z)$. The transformed two-port fixes zero
and the Schwarz lemma bounds the magnitude of the transformed second
load by its original magnitude. Thus

$$
|T_{f(w)}(f(z))|\le |T_w(z)|
=\frac{|Y_1-Y_2|}{|Y_1+\bar Y_2|}.
$$

The right-hand equality follows by substituting
$z=(Y_0-Y_1)/(Y_0+Y_1)$ and $w=(Y_0-Y_2)/(Y_0+Y_2)$ for real
$Y_0>0$. For a disconnected device the two outputs coincide. This
argument assumes the **same** two-port at each mounting at one frequency.
It allows the unknown device to change arbitrarily with frequency.
We take the calculated mouth as the load and look through the device
from the measurement side. Applying an inverse calibration correction
to an already measured value could reverse the direction of the test.
Radiation from the cable that interacts with the radiator itself,
different connections or calibration errors need not obey that model.

## Allowance for reading a graph

At a fixed frequency write each admittance as $G_i+jB_i$. Give each
of the four coordinates an independent allowance of ±$s$ in mS. The
squared distance is

$$
D^2=\frac{(G_1-G_2)^2+(B_1-B_2)^2}
         {(G_1+G_2)^2+(B_1-B_2)^2}.
$$

For positive conductances this increases with $|B_1-B_2|$.
Choose the nearest or most widely separated susceptances permitted
by the intervals. For fixed difference $b$, the minimum in one
conductance $g$ with the other held at $h$ is at
$g=\sqrt{h^2+b^2}$ clipped to its interval. Check all four edges.
If a minimum occurs inside both intervals, then $b=0$ and the
two conductances can be made equal on an edge too. The maximum
occurs at a corner. [distance.py](distance.py) uses these extrema
and checks a second, simpler hypothesis by holding one admittance
fixed at the 50 Ω match, 20 mS. Distance to this fixed point is
exactly $|\Gamma_{50}|$.

A lossless matched line keeps this distance fixed. Allowing attenuation
in a passive line still matched at both ends sets $S_{11}=S_{22}=0$
and gives $|f(z)|=|S_{12}S_{21}|\,|z|\le|z|$. Exclude that case
only when even the smallest measured reflection magnitude in the
allowed interval exceeds the calculated magnitude.

These tests allow a different phase at each frequency. The matched
delay test even allows it to differ between the two mountings.
A failed test excludes that model at the specified allowance.
Passing any test leaves other conditions unchecked. For example,
an actual cable of fixed length must impose related phases across
frequencies. Numerical errors in the forward model are separate.
No phase or geometry correction is applied to a measurement.

For a local sensitivity to discretization at 1,140 MHz, form an
interval around each nominal calculated component. Give it half-width
$\max(|\Delta G|,|\Delta B|)$ for the change under mesh refinement
at its mounting. Compute the largest possible calculated pair distance
in those intervals and compare it with the least possible measured
distance. For a matched delay, check for overlap of the two intervals
of reflection magnitude. This exercise asks how the exclusions change
on the observed scale of a refinement. It supplies no bound on the
error of either mesh.
