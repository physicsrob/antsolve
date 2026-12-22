# Test a feed explanation for the 60 mm rod

The measured curves and [previous discrepancies](../bond/README.md)
were known. The 1,140 MHz pair is the pilot for an explicit line.
That frequency is also where the original centered error was largest.
A circular disk at the same frequency tests the line against an
independent method. Preserve the original scores and solve all eight
frequencies at both mounting positions. Every comparison uses the same
readout at the roof. The hardware below the roof is a hypothesis.

* Keep the 100 mm cube, 780 mm square sheet, rod radius 0.8 mm,
  length 60 mm, and original two positions. Run an air-filled coax
  to the box roof, with a flush continuous pin of the rod radius.
  Choose the wall radius for 50 Ω in the circular limit. Use sixteen
  facets around the conductors, a flat capped tip and 24 axial intervals
  above the roof. Read the TEM waves on the pin. Repeat with a second
  source on the **same** cable in each solve. Keep both answers.
* Check residuals, conservation of energy and dependence on the
  current-sampling window. Compare to the independent rotationally
  symmetric solver on a disk of radius 50 mm. That solver uses an
  ideal shield below the disk. The surface model exposes the lower
  end of a shorted shield. Check mesh changes and compare both signs
  in the complex admittance before interpreting the differences.
* Separate the effect of the launch from changes to the rod mesh
  and closing the tip. Compare to the same tube with a 7.5 mm axial
  drive at its base and change its width. Check numerical resolution
  of the line and body. Test an alternative sheet size of 1,050 mm,
  also reported in the literature. Keep the tip 60 mm above the roof
  when testing a narrow stepped pin. Separately move the tip up by
  one rod diameter as a length sensitivity. These are local controls
  at 1,140 MHz, with the same changes at both positions. Do not
  select a new fixture by proximity to the graph.
* A matched lossless 50 Ω line of any length preserves reflection
  magnitude. Check this first. Then allow any common passive two-port
  at each frequency. Compare the distance between loads before and
  after this unknown device. It may shrink, never grow. Evaluate
  both tests at the nominal readings and with ±0.05, ±0.5 and ±1 mS
  per measured component. The first allowance covers numerical rounding.
  Check those illustrative scales against the four common frequencies
  of two secondary readings of the same published experiment.
  Neither reading supplies instrument uncertainty.

## Matched square and disk controls on Mann's rods

This extra control uses two of the [existing stations](../square/protocol.md).
The 74 mm rod has the largest magnitude of reactance at the measured
frequency. At 295 mm the earlier coarse screen comparison gives the
largest resistance change from replacing the square by a disk.
These results are known. We will keep both measured frequencies and
the original 1.22 m square mesh, including the cuts along the rods.
Adjust the concentric sheet rings to contain a circle at the specified
coax wall radius and repeat the standard voltage band on this mesh.
Keep that mesh outside the mouth when inserting the cable.

1. Use the original band on the open tube.
2. Use a continuous coaxial launch on that tube. Set pin radius to
   3.175 mm and wall radius to that radius times exp(50/60) to match
   the [disk calculation](../coaxial/README.md).
3. Close the rod tip, keeping the launch.
4. Change the ground to an equal-area disk, keeping the capped rod
   and launch. Compare the explicit 3D line on the disk with the
   independent rotationally symmetric aperture calculation.
   The latter has no exterior shield currents.

Neither the BNC dimensions nor the inside of the brass rod are known.
The four models test assumptions using the original observations.
Their results stay separate from the search for resonant frequency.

## Follow-up at 74 mm

The open tube with flush coax gave 63.41 − j16.41 Ω at 886.73 MHz
against Mann's equivalent dipole value of 64.30 + j0 Ω. We will
test two finite feed transitions **without moving the tip**. Both
use the same quarter-radius pin, 0.79375 mm, with a proportionally
smaller wall radius and a continuous 63.5 mm line. Raise the shoulder
one rod radius (3.175 mm), then one diameter (6.35 mm). Use a flat
shoulder and an open tip. These are mechanical proportions selected
for a sensitivity test. We do not know Mann's pin or shoulder dimensions.

Keep the square sheet and all its external triangles beyond the
previous aperture. Keep the original rod cuts above the first two
voltage-band widths. Read both models at the new mouth in the plane
of the sheet. Use 40 axial cells in the cable and 16 facets around it.
Check the same power, current fit and source perturbations as before.
Compare **both** R and X shifts with the trend for a change in rod
length. Do not adjust the height, transition or plane for agreement.

### Expected effect of exposing a narrow pin

Before solving either York transition we can estimate one contribution.
Assume a nearly constant axial current $I$ and circular magnetic field
$H=I/(2\pi r)$ in the annulus between pin radius $p$ and the original
tube radius $a$, over a height $h$. In the wide-tube case there is no
enclosed axial conduction current within that annulus. With the pin,
the additional magnetic energy at peak current is approximately

$$
\int_p^a \tfrac12\mu_0 H^2\,2\pi r h\,dr =
\tfrac12 I^2\,\frac{\mu_0 h}{2\pi}\log(a/p).
$$

A pure series inductance of this size would leave resistance unchanged
and increase the equivalent dipole reactance by
$2\omega\mu_0 h\log(a/p)/(2\pi)$, about **+9.8 and +19.6 Ω**
for the two pins. This local estimate neglects fringing at the shoulder,
electric energy, the change of aperture and any redistribution of
radiating current. The concentrations of field at both ends of such a
short pin overlap. Use the estimate only to motivate the sign and scale
of the test. Do not add this term to a calculated or measured impedance.

### Local numerical check

The first pin changed reactance by +8.58 Ω. Refine the taller of
the two shoulders, which compresses the tube cells at its base the
most. Repeat that geometry with twice the number of cells along the
cable, across the short, up the pin, across the shoulder, along the
compressed part of the tube and between the two aperture radii.
Keep 16 facets, both conductors, the rest of the tube, the outer grid
and all drive and sampling depths fixed.
