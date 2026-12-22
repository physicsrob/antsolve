# An oblique wire crossing the projection of a plate edge

Fix this last test after studying centered wires. Have the line and tube
investigators work separately, without seeing one another's values until
both have delivered their predictions. Both can use the existing sheet
and kernel code. This is a test of generalizing the conclusions about the
metal, not a comparison between wholly independent software packages.

Use free space, peak phasors proportional to $e^{j\omega t}$, frequency
299.792458 MHz, $k=6.283185308 f_{\rm MHz}/299.8$ and $\eta=376.73$ Ω.
Start with the [original dipole](../../../research/physics/first-experiment.md#fix-the-experiment).
Omit the cube. Use a square PEC sheet at $x=-d$, with
$-0.25\le y,z\le 0.25$ m. Set $d=0.035$ m. Its normal is $+x$.
Place the open PEC tube with radius 1 mm along

$$
r(s)=(0,0.18,0)+s(0,3/5,4/5),\qquad -0.25\le s\le0.25\ \mathrm m .
$$

The projected wire crosses $y=0.25$ m at $s=7/60$ m.
Apply 1 V peak along increasing $s$ over the central $0.5/21$ m of
continuous metal. Use the mean axial current there. Keep the wire,
drive and origin fixed. Increasing $d$ translates only the plate along
$-x$. The angle and offset deliberately break the earlier symmetries.
On a faceted tube take the specified radius to the polygon vertices.

Compute $Z$ in ohms and $F=\lim_{r\to\infty}r e^{jkr} E$ in volts
at the [oblique direction and polarizations](../joint/receive-protocol.md).
Include **both** polarizations and the absolute phase at the global origin.
Keep the drive voltage fixed. Compute derivatives of all three complex
numbers per metre of increasing $d$, including the changing phase of
radiation from the plate. Compare with radiated and accepted power.

The line calculation uses the Antsolve wire and an open electric sheet.
The second calculation uses a facet or circular solution for the wire and
an electric sheet. Vary the sheet resolution, especially the strip near
the wire and the rim. Check the wire separately. Use centered differences
at two or more fixed-mesh steps for the reference derivative. Preserve
the predictions before comparing them. Each group supplies a CSV
with common fields

~~~text
case,Z_re,Z_im,P_re,P_im,Q_re,Q_im,dZ_re,dZ_im,dP_re,dP_im,dQ_re,dQ_im,feed_W,radiated_W,last
~~~

Use case "prediction" for the chosen result and include sensitivity checks.
Mark the last refinements for the comparison with `last=1` and all
other rows with `last=0`. The [comparison code](compare.py) takes
the largest change across those refinements for each quantity.
Here P and Q are projections of the complex electric far field onto $p,q$.
Use Euclidean norms for the combined two-component fields and magnitudes
for impedance. Evaluate discrepancies relative to the tube prediction.
Aim for 1% in impedance, 2% in the field and 3% in each derivative.
Compare each last refinement to these same limits. If a last refinement
exceeds its target, label agreement unresolved. The two discretizations
can share sheet biases. Treat these criteria as a research test only.
