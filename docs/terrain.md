# Radial screens and two-media ground

NEC-2 has two distinct ways to model radial wires. Explicit [wire geometry](wire-geometry.md) produces individual unknown currents. A `GN 0` card with a positive second integer uses the historical radial-screen approximation. The latter changes the reflection coefficients and adds zero unknowns.

For an elevated junction, draw the radials. In
[guide 10](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/lineage/printed/guide10.nec) six 30 m wires join a
7.5 m vertical **1 cm above the soil**. At 10 MHz with `GN 2` both
Fortran programs give 93.2739 + j18.9954 Ω. The
[single-job calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/screen-ground.md) reproduces it with
78 segments. The screen option below models reflection at a ground
surface and has no connection point for the vertical.

```
CE Tilted dipole over a 32-wire radial screen
GW 1 7 .11 .04 .08 .15 .04 .56 .001
GE 1
FR 0 1 0 0 299.8
GN 0 32 0 0 13 .005 .3 .001
GD 0 0 0 0 4 .008 .26 .15
EX 0 1 4 0 1
RP 5 4 2 1000 5 15 20 100
RP 6 4 2 1000 5 15 20 100
EN
```

Here the first medium has relative permittivity 13 and conductivity 0.005 S/m. Each radial is 0.30 m long with wire radius 0.001 m. The second medium has relative permittivity 4 and conductivity 0.008 S/m. The edge is at 0.26 m and the step height is 0.15 m. The two RP cards share a solution with feed impedance 84.0098 + j3.1161 Ω. Their final total gains are 0.44 and 0.56 dB.

## Card and solution lifetime

`GN` changes the structure matrix. A screen requires reflection-coefficient ground, a positive count and positive dimensions. NEC-2 explicitly disallows combining that screen with the Sommerfeld option. With no screen, the last four real fields of `GN` assign the second medium, edge distance and height. A standalone `GD` assigns the same four values for later patterns without invalidating currents. A screen-bearing `GN` leaves an earlier `GD` in effect.

| RP mode | Field calculation |
| ---: | --- |
| 0 | Infinite first medium for the pattern, including when the matrix used a screen |
| 1 | [Cylindrical ground wave](ground-wave-kernel.md) |
| 2 | Linear boundary at constant x |
| 3 | Circular boundary about the z axis |
| 4 | Radial screen above the first medium |
| 5 | Radial screen plus a linear boundary |
| 6 | Radial screen plus a circular boundary |

For 2, 3, 5 and 6, the second medium is required. For 4, 5 and 6 over ground, the screen is required. The far-field observations retain the ordinary angular sampling, normalization, averaging and gain options.

### A pattern requested before GN

`GE 1` connects a wire end at the plane to its continuation in the basis. Only `GN` selects the electrical environment. In both historical readers an `RP` preceding the first `GN` computes a free-space pattern. A later `GN` cannot change a completed solve. This order occurs in public examples intended for host programs that interpret the cards differently.

For `RP 4` in free space, `RDPAT` still reports a screen with zero wires. It prints zero dimensions initially and retains the previous dimensions after `GN -1`. The screen contributes no field. The [paired controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_wire_geometry_reference.py) compare those two sequences with an ordinary free-space pattern and with a trigger after the screen has been enabled.

## Historical calculation

[The tensor implementation](../antsolve/kernels/terrain.py) keeps the independent constants from MAIN, EFLD, HSFLD, FFLD and RDPAT. Dimensions in those calculations are expressed in wavelengths. Let `w` be the wire count times normalized wire radius, and `d` the distance from the ground origin to the specular point.

* The EFLD and HSFLD branches use `ρ = sqrt(d² + w²)` for both the extent test and the screen impedance. They apply to a wire source in the impedance matrix and near fields, including wire-to-patch magnetic coupling.
* FFLD compares `d` with the radial length and then uses `ρ = d + w` inside the screen. It combines the screen and soil impedances separately for each segment. Beyond a cliff, the image picks up the second medium's coefficients and a two-way height phase. The screen takes precedence wherever its extent test succeeds.
* Patch-source terms use NEC-2's ordinary underlying medium. An explicit radial structure follows the same rules as other wires.

This reproduces the historical approximation. It does not establish physical accuracy for a finite ground contact, a real cliff edge or a sparse screen. The tests include perfect, simple finite and Sommerfeld first media, a grounded monopole, NE/NH, a mixed wire and patch structure, a plane wave, a frequency sweep, signed step heights, and directive and normalized observations. [Reproduction instructions and measurements](wire-geometry.md#local-checks) cover both native builds.
