# Why does the one-metre cube miss the published peak?

**The published result reappears when we reconstruct the published
discretization.** At 265.67 MHz we get $2411-j464$ Ω, within 9 Ω in both
components of the [filled symbol in Ilić et al., Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6).
One extra cut on each side of the wire moves the answer to
$2170-j548$ Ω. The difference from our [volume calculation](../../physics/ilic/README.md)
falls from 249 Ω to 11 Ω. Further refinement brings it to **0.34 Ω**.

The 1 m dipole has diameter 1 mm. Its axis lies 10 mm from the face
of a 1 m dielectric cube with $\epsilon_r=2$. We kept the wire, point
generator and field integrals from our [earlier study](../../physics/peak/README.md).
We reconstructed the paper's hybrid of finite elements inside the cube
and a method of moments on its boundary. Eight hexahedra and 24 square
faces give the reported 3,630 field and 1,547 exterior coefficients,
including eleven on the wire. The wire basis and precise drive are
[inferences](method.md#separating-the-generator-and-bare-wire-kernel).
With this one model, 86 of 99 [plotted ordinates](symbols.csv) agree
within 9 Ω and all 99 fit the [wider graph-reading estimate](controls.md#what-the-figure-resolves).

## A cube made of air

Change only the cube's permittivity to one. The boundary should disappear.
The reconstructed model instead moves the dipole from $2424+j317$ Ω
to $2666+j217$ Ω. Its radiated and accepted power still agree to better
than one part in a billion. [The lossless interior adds zero real work](method.md#matching-both-field-traces)
for any discrete current.

![Bare wire and best polynomial fits to axial surface current](profile.svg)

On that transparent face, the exact equivalent current for our wire
model follows directly from its magnetic field. The graph shows its
magnitude over the first 100 mm at a height of 250 mm. The model allows one cubic across
the entire 500 mm half-face. Even the **best cubic misses 65.7%** of the
profile in relative $L^2$ norm over that half. Four graded cubics reduce
the [minimum error](trace.csv) to 4.1%. This bounds the local current
error. Port impedance needs a separate test.

## The change in admittance across the peak

Compare $\Delta Y=1/Z_\mathrm{loaded}-1/Z_\mathrm{bare}$ in µS.
The bare wire has no boundary. All four columns use the same drive.

| MHz | Reconstructed hybrid | Refined hybrid | Refined boundary integral | Volume |
| ---: | ---: | ---: | ---: | ---: |
| 255.83 | −1.76 + j139.00 | 32.28 + j162.88 | 32.07 + j162.86 | 32.19 + j162.98 |
| 265.67 | −5.55 + j130.02 | 28.17 + j160.28 | 27.99 + j160.25 | 28.22 + j160.23 |
| 275.50 | −10.66 + j129.21 | 22.87 + j166.90 | 22.72 + j166.87 | 22.97 + j166.66 |

The reconstructed conductance change has the opposite sign at all
three frequencies. The [wire and drive controls](controls.md) move it
by less than 2 µS each. Refining the cube changes it by about 34 µS.
Every pair among the [three refined calculations](controls.md#the-remaining-depth-error)
agrees within 1.41 Ω and 0.33 µS. All share the bare wire. The refined
hybrid still has an air residual as large as 0.81 µS.

**Use the figure to test reproduction of the coarse model.** To judge
near-wire accuracy, require the transparent control, resolve the field
across the face and compare the complex change under refinement. The
paper reports numerical results. The evidence identifies a failure in
our reconstruction, with no access to the original code or the mesh of
the separate pure MoM curve.

[Protocol](protocol.md) · [Controls and reproduction](controls.md) ·
[Equations](method.md) · [Numerical replay](compare.py)
