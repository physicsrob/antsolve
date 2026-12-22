# Where does the current go on a buried radial?

[Bare stake results](../../experiments/physics/stake/README.md)

**Start with a vertical monopole fed against a single bare stake.** Put
the entire voltage span in air. This gives a physical return conductor,
one normal crossing and an independent axisymmetric reference. Rotational
symmetry also removes uncertainty about current crowding around the rod.
Keep NEC-2 deck behavior intact throughout.

## What has to change

The [design clearance check](../../antsolve/design/mesh.py#L248) rejects
contact, including [tangency of the wire surface](../../tests/test_design_mesh.py#L220).
The [radial screen](../../docs/terrain.md#historical-calculation) modifies
reflection coefficients. It solves no individual radial currents.
[NEC-2's guidelines](https://nec2.org/part_3/secii.html) warn that driving
against a zero-slope wire end at lossy ground can make the impedance depend
on source segmentation.

The [Sommerfeld study](sommerfeld.md) addresses reflection back into air.
[Burke and Miller](https://doi.org/10.1109/TAP.1984.1143220) also treat
transmission and wire penetration. I propose two separate experiments.

1. **Couple two separated wires across the plane.** Keep air–air reactions.
   For soil–soil use a [homogeneous lossy medium](uniform-medium.md) plus
   reflection from below. For air–soil and soil–air integrate transmitted
   plane waves with a common horizontal wavenumber and separate outgoing
   vertical wavenumbers. Use the same kernels for fields and port reactions.
   Extend the [nine-moment comparison](../../tests/test_solver_spectrum.py)
   to both transmission directions. Check raw reciprocal reactions before
   [averaging](../../antsolve/solvers/integrals/assembly.py#L254), tangential
   field continuity away from metal and disappearance of the interface as
   the media match.
2. **Join the two regions through metal.** Split the stake at the plane.
   For a bare, uniform cylinder crossing normally, keep axial current
   continuous. Allow independent one-sided slopes by releasing one
   [spline constraint](../../antsolve/solvers/sinusoidal.py#L97) there.
   Use real basis shapes with complex amplitudes. For $e^{j\omega t}$ set
   $\tilde\epsilon=\epsilon-j\sigma/\omega$. In a common axial direction,
   [NEC-4 equation 3-45](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=27)
   predicts $I'_{\rm air}/\tilde\epsilon_{\rm air}=I'_{\rm soil}/\tilde\epsilon_{\rm soil}$
   from continuity of the radial electric field. Compare the free slopes
   with that prediction and a second solve imposing it. A sloping
   penetration or a branched hub involves different local fields.

## Charge, contact and loss

For an ideal metal slice in homogeneous soil, outward normal field $E_n$
gives free charge per metre $q_f=\epsilon\oint E_n\,dl$. Current conservation
around its circumference gives

$$
-I'=\oint(\sigma+j\omega\epsilon)E_n\,dl
   =(\sigma/\epsilon+j\omega)q_f .
$$

The [existing charge sampler](../../antsolve/solvers/kernels.py#L142)
returns $-I'/(j\omega)$ and can average one-sided traces. In soil that
quantity includes conduction. Report both free-charge traces separately.
Count soil conduction once through the complex permittivity.
An intact lossless jacket permits displacement current and blocks direct
conduction. A contact film, exposed tip or partial burial requires its own
geometry or measured boundary law. [Electrode measurements and models](https://backend.orbit.dtu.dk/ws/portalfiles/portal/120988697/Ingeman_Nielsen_et_al_2015_Effect_of_electrode_shape_on_grounding_resistances_Part_I_The_focus_one_protocol.pdf#page=4)
separate bulk spreading resistance from local contact effects.
Calibrate the static reference using a hemispherical electrode of radius
$a$ flush with the plane, with perfect contact and remote return. Its
resistance is $1/(2\pi\sigma a)$. At radio frequencies specify both
feed terminals and leads. [Grčev et al., §III.C](https://manu.edu.mk/wp-content/uploads/2017/11/11-2005-Grcev-van-Deursen-and-van-Waes-Lightning-Current-Distribution-to-Ground-at-a-Power.pdf#page=3)
explain why the voltage depends on the measurement path.

## Decision experiment

At 7 MHz try a 10 m upper arm, 10 mm radius, 50 mm feed span starting
100 mm above soil, and a 2 m stake of equal radius in homogeneous soil
with $\epsilon_r=13$, $\sigma=0.005$ S/m. Match the impressed axial field
and mean-current port in an axisymmetric finite-element calculation
resolving the cylinder and caps. Refine both models independently. For
perfect metal and peak phasors, compare accepted power with
[upward radiation](../../antsolve/design/diagnostics.py#L83) plus
$\frac12\int_{\rm soil}\sigma|\mathbf E|^2\,dV$, bounding the omitted
tail. Cross-check soil loss against net downward Poynting flux at the
interface outside the rod, including fields from the buried current.
Test leakage locally by integrating conduction and displacement current
over the submerged cylinder from several depths to the tip.

**Difficulty is high.** The transmitted kernel becomes singular at a
shared endpoint. Integrate its local static part over the actual cylinder.
Reject the thin-wire crossing if converged impedance differs by over 2%
from the reference or power fails to close within 1% after numerical
uncertainties fall below those proposed budgets. If this fails, resolve
the contact as a conducting surface. Check depth derivatives against
centered differences with fixed crossing topology and quadrature order.

After the stake passes, add a buried hub and explicit radials. Compare the
[NEC-5 §4.3](https://www.scribd.com/document/628476707/NEC5-Validation-Manual-092419)
32-radial efficiency sweep separately, matching its sloped leads.
[Burke and Miller, figure 4](https://www.osti.gov/servlets/purl/5988901#page=5)
offer a fixed-copper comparison using received power density. Neither
numerical curve establishes the contact quality of a real installation.
