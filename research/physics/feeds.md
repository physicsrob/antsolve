# What does the voltage source represent?

[Gap and continuous-drive results](../../experiments/physics/feed/README.md)

**Proposed experiment.** Measure how much a real separation between two
flat-ended rods changes the predicted admittance of a dipole. Keep the
existing voltage span as a control. A declared gap width alone cannot tell
us how a cable, balun or pair of solder tabs excites those rods.

## What the present tests establish

The [terminal points](../../antsolve/design/physical.py#L71) define a straight
active span of length $g$. Antsolve distributes voltage by
[length fraction](../../antsolve/solvers/problem.py#L224) and measures the
[same weighted sum](../../antsolve/solvers/kernels.py#L342) of
[interval means](../../antsolve/solvers/sinusoidal.py#L69). Thus the current
paired with peak voltage $V$ is $I_p=g^{-1}\int_{\rm span} I(z)\,dz$.
The [unequal-cut test](../../tests/test_solver_design.py#L157) checks this
pairing. The [independent cylinder calculation](../../experiments/galerkin/reference.md#scope)
retains a continuous shell through the drive. Neither test resolves charge
on two facing metal disks. A missing reactive current can leave
$\tfrac12\operatorname{Re}(V I_p^*)$ unchanged.

## A reference with a real gap

Start with two coaxial perfect conductors of radius $a$, separated by air,
including the facing disks and the outer ends. Keep the tip-to-tip length
fixed. First solve the axisymmetric electrostatic problem at potentials
$\pm V/2$. Extract the capacitance from both charge and field energy.
In a separate two-disk calculation verify the fringe term against
[Reichert and Ristivojevic](https://doi.org/10.1103/PhysRevResearch.2.013289).
Only the leading small-gap limit $gC\to\epsilon_0\pi a^2$ should transfer
directly to long rods. With $e^{j\omega t}$, take the low-frequency limit
at each fixed gap before comparing $\operatorname{Im}Y/\omega$ with $C$.

For a full-wave reference, try an ideal balanced source injecting a
prescribed axial current $I$ across a circular area $A$ within the gap.
Use $J_s=\hat z I/A$ directed from minus to plus. Enforce charge
continuity where it meets each disk. Include the source in the total
field and its own work. Define the peak port voltage by
$V=-A^{-1}\int_{\rm driven\ volume} E_z\,d^3r$, so the delivered power
is exactly $-\tfrac12\operatorname{Re}\int E\cdot J_s^*\,d^3r$.
Solve the axisymmetric Maxwell problem with finite elements and an
outgoing boundary. Vary that boundary and the source radius separately.
Use a three-dimensional reference when adding an off-axis object.

## When can the wire model suffice?

Test a local shunt correction using **only the difference** between the
static rod capacitance and the low-frequency capacitance of the driven
span. Adding a whole parallel-plate term risks counting stored energy
twice. [Wu’s coaxial analysis](https://nvlpubs.nist.gov/nistpubs/jres/67D/jresv67Dn1p83_A1b.pdf)
supports a local capacitance for particular electrically thin fixtures.
Extending that idea to these terminals is a hypothesis.

At each frequency measure $\Delta Y=Y_{\rm loaded}-Y_{\rm bare}$ as
the [cube](dielectric-boundaries.md) moves. A fixed parallel correction
cancels exactly in $\Delta Y$. It generally survives in $\Delta Z$.
If the resolved and wire predictions for $\Delta Y$ disagree beyond
independent mesh uncertainties, reject the fixed shunt. Check the bare
rods first at $g/a=0.1,0.5,2$ and repeat near resonance and antiresonance.
Compare admittance gradients on fixed mesh connectivity with centered
perturbations, refining the rims separately.

As an independent check, [Stevens and Martens, Figs. 11–12](https://backoffice.biblio.ugent.be/download/328395/562786#page=7)
report measured admittance de-embedded to a 1 mm gap on a 149 mm dipole
of radius 1.8 mm at 900 MHz as a plate approaches. Account for the finite
plate and their prescribed aperture field. For a new measurement,
de-embed the uniform single-mode line to its end. Any transition from
there to the gap still needs calibration or explicit modeling.
Fixture radiation and common-mode coupling remain. The static test is
moderate work. Accurate rim fields, explicit return conductors and a
calibrated fixture make the dynamic comparison substantially harder.
