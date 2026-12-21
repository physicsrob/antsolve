# Complex fields and outward power

Use the fixed study cases below with 1 V peak, $\exp(+j\omega t)$ and $F_\theta = R \exp(+jkR) E_\theta$ in the far limit. Evaluate in the xz plane at $\mu=\cos\theta=0,0.4,0.8$. Treat a ratio of complex magnitudes alone as insufficient for a phase test. Use the largest $|F-F_0|/|F_0|$ at these three angles.

* **Span.** The [203.2 mm dipole](../../physics/jacket/README.md) has metal radius 0.315 mm, drive span 2 mm and $L/\lambda=0.435$. Try bare metal, flush insulation with outer radius 1.85 mm and $\epsilon_r=2.3$, and the same with $\epsilon_r=2.3-j0.1$.
* **Gap.** The [285 MHz feed](../../assembly/feed/README.md) uses 500 mm overall length, 1 mm radius, a 2 mm air gap and a uniform current filling the central 0.5 mm radius. Try bare metal and a collar of $\epsilon_r=2-j0.1$, length 4 mm, running from radius 1.05 to 1.5 mm.

Retain all three meridian levels. For the finest aim for the following numerical agreements. These are engineering checks for these models only.

1. Within 0.05% of the transform of physical currents in the same solution. Compare the bare span against the [spectral solution](../../physics/jacket/spectral.py) within 0.1%. Also compare to the separately solved [surface currents](../../assembly/feed/solve.py) on the nominal grid for both gap cases within 0.1%, and within 2% of the complex field *change* on fitting the collar.
2. Within 0.05% of accepted power less heating. Within 0.2% of each independent real Poynting flux across finite cylinders. Use cylinders extending 32%, 53% and 71% into each air margin in both coordinates. Keep the worst error across these three. Require the change from angular order 16 to 32 below one part per million.
3. Check sensitivity of the complex field and radiated power with respect to the real part of relative permittivity at fixed loss. Compare an infinitesimal change with a centred pair of perturbed solves on level 1, within 0.1%. Include a nominally transparent jacket so the derivative at zero contrast must survive.
4. Report the change on omitting the source current in the physical gap, or the polarization current in the lossy span model, while keeping all solved currents fixed.

An independent analytic point source in [the installed tests](../../../tests/axial/test_flux.py) checks sign, scale, azimuth, mirror symmetry and complex drive sensitivity without any antenna solve.

## Follow-up on small differences

Level 1 missed the proposed 2% scale for the *change* produced by the collar, while each separate field agreed within 24 parts per million. Levels 2 and 3 both met it, with a larger mismatch on level 3. Repeat the subtraction with a transparent annulus on the identical collar grid. This extra comparison changes both the mesh and the integration cylinder used in the air calculation. Keep the original controls and scales.
