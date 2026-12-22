# Global balance can hide power at the feeder bends

**On the 25-segment doublet, Galerkin testing leaves 61 µW flowing out of an undriven region.** That is 83% of the corresponding center-testing discrepancy and 34% of the Galerkin solution's own accepted power. Its total radiated and accepted powers agree within 1 pW. Moving the measurement boundary on a finer mesh can even reverse the sign of the local discrepancy.

## Same antenna, same current functions

This follow-up to the [testing experiment](protocol.md) uses the [explicit feeder](meshes.py) at 7.1 MHz. Two 10 m arms join a 14 m pair. Each spacing is a separate antenna. The 1 V bridge stays intact as the passive segment length halves. All wires have radius 1 mm. We compare the original solve (`legacy`), accurate point testing (`center`) and integrated testing (`galerkin`) with the same sinusoidal current functions. Only the last two use a common reduced equation with the same constants and source integration.

The [real power balance](../../compatibility/validation/mesh/laws.md#power-leaving-the-antenna) for a lossless perfect conductor predicts zero net power flowing out of a region containing only passive wire. Around the source, it predicts the accepted power. We integrate $\frac{1}{2}\operatorname{Re}(\mathbf E\times\mathbf H^*)$ with outward normals on two cubes centered at $(0,0,15)$ m and $(0,0,1)$ m. We omit the metal cross sections. The [pierced faces](../../compatibility/validation/mesh/regions.py) use the actual wire axes at $y=\pm 25$ mm or $\pm 50$ mm. The upper cube cuts the two arms and both feeder wires. The lower cube cuts only the feeder pair.

[Measured powers](evidence/flux.csv) in µW for the original 0.50 m half-side. **Global** is far-field power minus accepted power. **Drive** is the lower flux minus accepted power. **Upper** is the net upper flux. **Rest** is global minus drive and upper, inferred by subtraction. All three methods use the mean current across the impressed field for the work port.

| Spacing | Passive length | Segments | Testing | Accepted | Global | Drive | Upper | Rest |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 5 cm | 2 m | 25 | Center | 114.6195 | +71.141 | −0.038 | +73.092 | −1.913 |
| | | | Galerkin | 178.8413 | <0.000001 | +0.638 | +60.781 | −61.420 |
| 5 cm | 1 m | 49 | Center | 127.8804 | +56.554 | −0.109 | +65.054 | −8.391 |
| | | | Galerkin | 178.9037 | <0.000001 | +0.683 | +31.534 | −32.217 |
| 10 cm | 1 m | 49 | Center | 108.0696 | +24.666 | −0.308 | +30.854 | −5.880 |
| | | | Galerkin | 131.3803 | <0.000001 | +0.732 | +14.817 | −15.549 |
| 10 cm | 0.5 m | 97 | Center | 118.3983 | +10.905 | −1.553 | +12.391 | +0.067 |
| | | | Galerkin | 131.4679 | <0.000001 | −0.591 | −5.750 | +6.341 |

Across the three box sizes the legacy and accurate center values differ by less than 0.00004 µW for either local discrepancy. At the 0.50 m cut, Galerkin testing reduces the magnitude of the upper discrepancy in every comparison. The drive discrepancy grows in magnitude in three of four comparisons. A large change in accepted power also makes the percentage sensitive to which solution supplies the denominator.

## Moving the boundary

Galerkin upper flux in µW, with all currents held fixed within each row.

| Spacing | Segments | 0.30 m | 0.50 m | 0.70 m |
| --- | ---: | ---: | ---: | ---: |
| 5 cm | 25 | +61.422 | +60.781 | +54.042 |
| 5 cm | 49 | +45.276 | +31.534 | +11.792 |
| 10 cm | 49 | +19.880 | +14.817 | +5.893 |
| 10 cm | 97 | +6.800 | −5.750 | −2.732 |

For the 97-segment case, expanding the upper cube from 0.30 to 0.50 m changes the flux by −12.550 µW. Integrating directly **from the nominal metal into air** on the added cylindrical strips gives −8.303 µW on the arms and −4.247 µW on the feeder pair. These terms explain the reversal. For the 25-segment case the same move adds +4.098 µW on the arms and −4.738 µW on the feeder pair. A small net change can itself hide cancellation.

The strips expose power crossing a surface on which a perfect conductor should have zero normal real flux. They also check the calculation. The [air between nested cubes](../../compatibility/validation/mesh/cuts.md) has no sources, so outer flux minus inner flux must equal the sum on the added strips. The CSV stores strips and closure errors against the preceding smaller half-side. A box measures the entire enclosed region. These results cannot locate a fault at a single junction or establish which impedance is physically correct.

## Moving cuts at fixed count

On the [25-segment, 5 cm pair](evidence/flux_moves.csv), changing two successive 2 m spans to 1 m then 3 m outward from the upper bends on both arms and both feeder wires **reduces the Galerkin upper flux by 22–67%**, depending on the cut. Its input impedance changes by only 0.358 Ω (0.036%), compared with 25.060 Ω (2.63%) for center testing. Moving cuts only at the shack changes the Galerkin upper flux by less than 0.00003 µW. All four meshes use the original physical apertures. Raising surface and field orders together from 16/12 to 24/18 changes these fluxes by less than 0.000005 µW.

| Moved cuts | Center, 0.50 m (µW) | Galerkin, 0.30 m (µW) | Galerkin, 0.50 m (µW) | Galerkin, 0.70 m (µW) |
| --- | ---: | ---: | ---: | ---: |
| None | +73.092 | +61.422 | +60.781 | +54.042 |
| Shack | +72.960 | +61.422 | +60.781 | +54.042 |
| Upper bends | +63.754 | +47.699 | +35.666 | +17.588 |
| Both ends | +63.639 | +47.699 | +35.666 | +17.588 |

## Integration checks

[The calculation](flux.py) evaluates exterior fields directly from each solved filament current. For $G=e^{-jkR}/(4\pi R)$, tangent $\mathbf t$ and segment coordinate $s$ in wavelengths, the contributions are

$$
\mathbf E=\frac{-j\eta}{k\lambda}\int (k^2\mathbf 1 + \nabla\nabla)G\,\mathbf t\,I(s)\,ds,
\qquad
\mathbf H=\frac{1}{\lambda}\int (\nabla G\times\mathbf t) I(s)\,ds.
$$

We use the same `NEC2.eta`, `NEC2.two_pi` and wavelength as the [far-field integral](../../antsolve/solvers/fields.py). At axial coordinate $z$ and radius $\rho$ the [direct field substitution](../../compatibility/validation/mesh/thin-wire.md#how-we-checked-the-field-evaluation) $s=z+\rho\sinh u$ keeps panels at most 1.5 wide in $u$. Strip integration splits at segment edges and resolves the wire radius near both ends.

- Raising field order from 12 to 18 at surface order 16 changed either box result by less than $3\times10^{-11}$ µW.
- Raising surface order from 16 to 24 at field order 18 changed either box result by less than $5.1\times10^{-6}$ µW. The strip azimuth count rose from 8 to 12.
- The largest shell closure error at the higher orders was below $4.7\times10^{-9}$ µW. The [tests](../../tests/test_galerkin_flux.py) also check the actual apertures, compare against tighter backend field projection and recover dipole far power through an unpierced cube.

These differences probe numerical integration for fixed currents. They give no error bound for the reduced wire equation, physical joint, source or mesh.

## Reproduce

From the repository root, allow about three minutes on one CPU.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m experiments.galerkin.flux > /tmp/galerkin-flux.csv
.venv/bin/python -m experiments.galerkin.flux --moves > /tmp/galerkin-flux-moves.csv
.venv/bin/python -m unittest tests.test_galerkin_flux
~~~
