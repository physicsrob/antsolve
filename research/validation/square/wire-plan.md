# Finite square wire screens for both historical solvers

The [main comparison](README.md) changes both the solver and the ground
model. A wire code can approximate a finite square plate. How much of
the resistance difference survives when both programs have the actual
screen outline? The measurements, the infinite-plane predictions and
the Antsolve surface results are known. Set these additional controls
before calculating the finite wire predictions.

Use every height and measured frequency in [Mann’s table](../york/table.csv).
Keep the earlier image results in the overview so comparisons with
the earlier experiment use the same inputs. Show the finite results
separately, whether better or worse.

* Set the square side to 1.22 m. Use both [equal-area grid
  resolutions](../monopole/extension.md#finite-grid-nec2dx-and-opennec-models)
  with a half side of 610 mm taking the place of the disk radius. Keep
  every cell, including corner cells. The sheet occupies its full
  square footprint. No ground plane lies underneath it. The grid
  approximation is least well specified at changes of pitch, the feed
  and the sheet edges.
* Use the same 3.175 mm metal radius as in the earlier image dipole.
  Let N be its odd segment count and h the measured rod height.
  Place one wire segment from zero to h/N and drive it. The remaining
  (N−1)/2 segments are each 2h/N long. This keeps the full geometry,
  segment ends and source span on the positive side of the image
  dipole and matches the Antsolve voltage band. The driven segment
  is only about 1.5 wire radii long. Keep that limitation visible.
* Use the original kernel of NEC2DX and OpenNEC and multiply the
  physical feed impedance by two. Take the finer screen for both
  programs on every rod. Report resistance error over all twelve, the
  six shortest and four longest, plus absolute reactance at resonance.
  Compare with identical selections in the surface and image studies.
* Independently integrate the full radiated power on the same two
  angular grids used on circular screens. Report any deviation from
  unity larger than 1% and every change of complex equivalent impedance
  exceeding 1 Ω from one grid to the other. These are numerical checks,
  separate from agreement with Mann. A close prediction from an
  imbalanced grid cannot validate the wire approximation.
