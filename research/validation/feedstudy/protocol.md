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
