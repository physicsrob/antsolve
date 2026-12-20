# Independent checks for the round conductors

Freeze these inputs and comparisons before producing predictions. Both
teams commit their own numerical records before exchanging the reserved
values. Keep the first comparison, including any unresolved cases.

Use open, perfectly conducting circular sheets in free space. Use metres,
peak phasors with $e^{+j\omega t}$, $\eta=376.73$ Ω and
$k=6.283185308 f/(299.8\times10^6)$ rad/m. Drives act on uninterrupted
metal. For an axial voltage rise $V$ over length $g$ apply $V/g$ and
measure the axial current integrated around the ring and averaged over
the span. Use the original global origin for all radiation phases.

## Two close wires

Use two straight tubes of radius 1 mm from $z=-20$ to $+20$ mm, centered
at $(x,y)=(0,0)$ and $(d,0)$, at 1.8 GHz. Both voltage rises point along
$+z$ from $-2$ to $+2$ mm. Move only the second tube along $+x$.
All spacing derivatives are **per metre**, holding the drive voltages
fixed. Multiply by 0.002 for the older per-diameter slopes.

* **Control.** Use $d=2.20$ mm (0.20 mm air gap) and the
  [published equal and opposite excitations](../../joint/wire_modes/README.md).
* **Reserved.** Use $d=2.34$ mm (0.34 mm air gap). Keep the equal
  and opposite tests and also apply $(1,-0.4+0.7j)$ V.

For equal $(1,1)$ V and opposite $(1,-1)$ V drives report each conductor's
current divided by its own drive, giving $Y_+$ and $Y_-$ respectively.
The full admittance matrix has diagonal $(Y_++Y_-)/2$ and off-diagonal
$(Y_+-Y_-)/2$. For the reserved mixture compare both complex currents
$I=YV$ and both derivatives $I'=Y'V$. For each drive compare feed work
$\operatorname{Re}(V^H I)/2$, integrated radiation, and the two complex
far-field components at the applied voltage. Compare both drive
symmetries separately to avoid hiding the weakly radiating mode.

## Doublet and isolated support

Use the [7.1 MHz doublet](../../bends/methods.md#geometry-and-drive), with
the 1 V rise along $+y$ from $-20$ to $+20$ mm at $z=1$ m. Compare the
10/10, 9/11 and 11/9 m arm reaches, negative-$x$ side first. Record the
two ring currents in $+z$ at $z=8$ m and their half-sum and half-difference,
positive-$y$ leg first. Use unit voltage for the current check.

With equal arms add an open, passive tube of radius 10 mm from $z=2$ to
14 m at $x=0$, $y=0.036+h$ m, with surface clearance $h$ in metres.
No drive or load acts on this tube. Use $Z_0$ without the support, and
$\Delta Z(h)=Z(h)-Z_0$ on the same doublet mesh. Compute
$R(h)=|\Delta Z(h)|/|Z_0|$. For pattern comparisons rescale each solution
to 1 W accepted power by **positive real** scaling, including the bare
antenna. Compare the vector change $\Delta F=F(h)-F_0$ at that power.

The other team supplies one proposed 5% clearance in [0.05, 2] m. Check
that clearance and 0.95 and 1.05 times it within the interval. Do not
search for a second answer. Use a smaller symmetric perturbation for the
local slope if necessary. Require $0.045\le R\le0.055$, consistent
directions on both sides and a change in estimated clearance under
independent refinement below 5% of the proposal. Convert each last
change in $R$ into metres by dividing its magnitude by $|dR/dh|$.
If the local slope is indistinguishable from zero, reverses within the
bracket or lacks two sides, leave the decision unresolved. If the
candidate finds no crossing, compare the requested endpoint and a
nearby interior check without claiming a clearance.

## Fixed scales and decisions

For both fixtures use the [oblique components](../../physics/joint/receive-protocol.md)
of $F=\lim_{r\to\infty}r e^{jkr}E$ along $\hat n=(2,-1,2)/3$,
$p=(-4,2,5)/(3\sqrt5)$ and $q=(1,2,0)/\sqrt5$.
Use complex absolute errors, separately for each port, and the complex
Euclidean norm across the two polarizations. Divide by the larger of the
fine reference magnitude and the floor below.

| Comparison | Limit | Floor |
| --- | ---: | ---: |
| Pair modal $Y$ and mixed-drive $I$ | 1% | 1 µS or 1 µA |
| Pair spacing derivative of $Y$ or $I$ | 3% | 0.001 S/m or 0.001 A/m |
| Doublet $Z$ and support $\Delta Z$ | 1% | 0.01 Ω |
| Support $\partial_h\Delta Z$ | 3% | 0.1 Ω/m |
| Ring currents, half-sum and half-difference | 1% | 1 µA |
| Complex $F$ or support $\Delta F$ | 2% | 10 µV |
| Pair feed work and radiation | 1% | 1 nW |

Each independent last refinement must move the result by less than half
the corresponding comparison limit. Keep changes from angular order,
axial resolution and quadrature separate. Treat a comparison that lacks
resolution as unresolved. Require the power imbalance to stay below
0.1% of accepted work, including the weakest pair eigenmode. A small
imbalance alone cannot establish accuracy.

The [spectral cylinder calculation](../../physics/coupled/method.md) has
different basis functions and integration from the installed solver.
The doublet check shares the [earlier smooth-sheet model](../../bends/methods.md),
including its self interactions. Test the new support reaction separately
and state what remains common. Copper heating has a separate study.
