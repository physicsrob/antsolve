# A wire, a metal reflector and a solid dielectric

The studies below established feasibility. The [follow-up](../joint/README.md)
uses an [installed solver](../../docs/dielectrics.md) for the same antenna
and tests a position chosen by its gradient.

**We can solve for current on a wire, current on a sheet of metal and
polarization inside a solid in one electromagnetic problem.** Each
object changes the fields driving the other two. A thin wire can stay
cheap to model until something nearby concentrates the current on one
side. Then we can let the current vary around the circumference.

We tested that idea by sliding an 80 mm dielectric cube between a dipole
and a reflector at about 300 MHz. The cube adds **1.98 Ω of reactance**
to the dipole by itself and **3.77 Ω** with the reflector present.
Moving the cube 10 mm toward the wire raises the latter to **4.97 Ω**.

[![Dipole, square reflector and 80 mm cube. Moving the cube toward the wire increases added reactance, especially with the plate present.](joint/motion.png)](joint/README.md)

[Run a small example](joint/README.md#try-a-single-placement) ·
[Three-object experiment](joint/README.md) ·
[Results by physical problem](results.md) ·
[Equations and derivatives](joint/method.md) ·
[Original proposals](../../research/physics/README.md)

These are numerical research prototypes. They leave the installed Antsolve
and NEC-2 solvers, input decks and public Python interface unchanged.

## Why trust that change?

We made a prediction using the electric field in **empty air** before
introducing the dielectric. It gave us a way to test whether every object
acts on both of the others.

| Test | What happened |
| --- | --- |
| [Start filling the cube](joint/README.md#a-prediction-we-could-check-before-loading-the-antenna) | The reflector's contribution to the initial detuning slope agreed with the air prediction within 0.134%. Missing the direct field between plate and cube gave 96.7% error. |
| [Fill it completely](joint/README.md#fill-the-cube-and-let-everything-respond) | Solving throughout the volume and solving on the boundary agreed within 0.045% on the impedance change with the reflector. Both used the same conductor model. |
| [Reverse the experiment](joint/receive.md) | In two polarizations the solid models agreed within 0.15% on the change in far field. Each also reproduced its transmission result in reception. |
| [Make the material lossy](joint/method.md#vary-the-material-inside) | In the uniform lossy case, the fine grid predicts 28.04 µW of heating. On a smaller grid, flux into a box around the cube agreed with heating inside to 0.0012%. A separate graded block exercised 3,456 material derivatives. |

A [published one-metre cube](figure6/README.md) is a harder test.
Two calculations with the same assumed wire and feed agree with each
other to **1.5 Ω** near the peak. Both differ from the published
numerical prediction by **about 10%**. The volume calculation misses
by 246 Ω. A [coarse surface model](peak/README.md) reproduces a
conductance change in the range read from the graph, then gives a
spurious response when the cube is assigned the properties of air.
The cause of the published discrepancy is still open.

## Where the mesh matters

![In two equal-cost comparisons, resolving the narrow strip facing a wire improves a metal reflector's reactance slope and a dielectric cube's conductance change.](refinement.png)

In front view the wire runs down the center of each square. These were
different antennas. On the [reflector](clearance/README.md), the original
mesh missed nearly half the return current in a 30 mm strip under the wire.
On the [cube](peak/README.md), a transparent-interface test exposed a
similar deficit in the equivalent current across a 20 mm strip.
The wire diameter is exaggerated and only the nearest cube face is shown.
[Rebuild this figure](refinement.py) from the saved results with
`python -m experiments.physics.refinement`.

In a [blind test with a tilted dipole](offset/README.md), one end
projected past the rim. As the reflector moved, the line and circular
tube models gave impedance slopes that differed by 0.15%. Their field
slopes differed by 1.61% across two polarizations. With either model,
resolving the rim mattered for impedance.

## What I would build first

1. **Get a wire and a thin reflector right in Antsolve.** Use an electric
   field equation with currents crossing shared triangle edges. Test the mutual
   interaction both ways. On a [public TV antenna](reflector/README.md)
   this changed the ratio of radiated to accepted power from 56.58%
   to 100.015%. Keep historical deck interpretation in the compatibility
   path. Retain warnings for bonds, closed metal and ambiguous geometry.
2. **Let the physics decide how much of a wire needs a surface.**
   Keep the inexpensive wire where it works. Give the two conductors of
   a [ladder line](doublet/reduction.md) independent currents, with more
   freedom near the bends. A [local electric-field check](doublet/passive.md)
   located the largest angular current error in all twelve paired-profile
   comparisons on a reserved doublet. Use it to suggest where to refine,
   then check the quantity being optimized. A [coarse reflector](clearance/README.md)
   got the direction of the reactance change wrong while conserving energy.
3. **Add a separate homogeneous solid, with the volume calculation as a
   check.** Use its boundary when material is uniform. Keep the volume
   option for continuously varying material. Require agreement on the
   change, its derivative and absorbed power. Treat contact, sharp
   corners and internal interfaces as separate physical problems.

The [ground work](lowwire/README.md) can advance independently. A direct
Sommerfeld calculation met the impedance, field and sky-power targets on
all five low-wire benchmarks. Current around each circumference was
assumed uniform in that comparison.

## Check the evidence

From the repository root, the following standard-library command recomputes
the main comparisons from saved tables, including the published discrepancy.
It reads files without running simulations.

~~~sh
python -m experiments.physics.check
~~~

To exercise the coupled field solver, use the [twelve focused tests](joint/method.md#run-the-study).
Each entry in the [study guide](results.md) links to its own geometry,
source material, raw results, limits and reproduction instructions.
Run the numerical studies from a full checkout. The package installer
leaves out the experiment programs and reference tables.

The main numerical environment used Python 3.12.3, NumPy 2.5.5, SciPy
1.16.3, PyTorch 2.13.0+cpu and GCC 13.3 with OpenMP. The conductor-loss
reference also used mpmath 1.3.0. For figures and PDF readings we used
Python 3.13.12 with Matplotlib 3.11, Pillow 13, NumPy 2.5, SciPy 1.18 and
Poppler 24.02. Set one thread per worker for BLAS and OpenMP. These are
the environments used for the research, separate from the runtime
dependencies of Antsolve.
