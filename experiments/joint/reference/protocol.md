# Independent placement test

Use the [nominal dipole, plate and 80 mm cube](../../../research/physics/first-experiment.md#fix-the-experiment)
in air with a fixed 1 V peak drive. Keep the frequency, constants and
the central span of uninterrupted metal fixed. Use the original origin for
all radiation phases and the two
[oblique polarizations](../../physics/joint/receive-protocol.md)
at $\hat n=(2,-1,2)/3$.

* **Nominal.** Use cube center $(-75,25,155)$ mm.
* **Reserved.** Put the cube at $(-70,-45,-170)$ mm. This moves it toward
  the wire, onto the opposite arm and entirely to one side of the plane
  $y=0$. There is 40 mm of air between its nearest face and the plate.
  The nearest corner in the transverse plane is $\sqrt{30^2+5^2}$ mm
  from the wire axis. Keep the axes fixed.
* **Design.** Receive a single displacement in the interval [0,10] mm,
  chosen by the surface solver alone. Move from the nominal position along
  positive $x$ and use a lossless cube with $\epsilon_r=2$. Rebuild the
  reference mesh at this position. Compare the added reactance with
  **4.50 ± 0.05 Ω**. If the last independent refinement moves the result
  by more than 0.02 Ω, call it unresolved.

Use $\epsilon_r=2-0.2j$ for both lossy cases under the $e^{+j\omega t}$
convention. Measure complex differences from air **on the same metal**.
The port impedance is $Z=1/I$ for the mean feed current $I$. Take
$F=(p\cdot E,q\cdot E)\,r e^{jkr}$ at large range. Differentiate the
differences with respect to center coordinate $x$ in metres and to the
real part of relative permittivity at fixed loss. Also compute feed work,
radiated power and heat.

| Observable | Discrepancy limit | Minimum reference scale |
| --- | ---: | ---: |
| $\Delta Z$ | 1% | 0.01 Ω |
| $\Delta F$ | 2% | 10 µV |
| $\partial_x\Delta Z$ | 3% | 0.1 Ω/m |
| $\partial_x\Delta F$ | 3% | 0.001 V/m |
| $\partial_{\mathrm{Re}\epsilon_r}\Delta Z$ | 3% | 0.01 Ω |
| $\partial_{\mathrm{Re}\epsilon_r}\Delta F$ | 3% | 10 µV |
| Heat | 1% | 1 µW |

Use complex magnitude for impedance and the complex Euclidean norm across
both polarizations for field. Divide by the larger of the fine volume
reference norm and the specified floor. Compare every last independent
refinement with **half** that row's limit. Keep the energy discrepancy
below 0.1% of port work. If the meshes cannot meet these targets, retain
the provisional results and flag the affected comparison as unresolved.

The reserved case uses independent predictions. Commit each team's
outputs before releasing them to the other team. Keep this criterion even
when the individual models meet all the power and reciprocity checks.
