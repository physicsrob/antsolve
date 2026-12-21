# Predict the other fourteen monopoles before scoring them

[Hynes and Vaughan (2024), Table 2](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2024RS008068)
and [the OSF record](https://doi.org/10.17605/OSF.IO/PKE4B) define 18 rod and disk
combinations. Four 125 mm results were already used in the
[earlier comparison](../../../experiments/lab/screen/bare.md). The
[manifest](reserve.csv) has all fourteen others. These are **held out within
one published campaign**. The paper, its comparison with FEM, the disk
family, filenames and offsets are known. The raw amplitudes in these
fourteen files were left unopened in preparing this record.

## Before seeing the traces

* Use the existing [axisymmetric research model](../../../experiments/lab/screen/disk.py).
  Reuse the earlier feed hypothesis. The pin radius is 0.625 mm, the inner
  wall radius 2.095 mm and the lossless coax fill has εᵣ = 2.1. Use the
  measured rod radii and lengths, a flush connection and zero-thickness
  perfect disks. The real disks were 0.8 mm copper. Omit solder, cable
  exterior, ferrites and chamber reflections. This is an independent model
  for a laboratory fixture, separate from the production wire solver.
* Compute the physical monopole impedance and 50 Ω reflection at each printed
  frequency, using c = 299792458 m/s. Repeat at the frequency embedded
  in each filename as a sensitivity check. The printed 855.6 MHz,
  857 MHz filename and 856.55 MHz implied by a nominal 350 mm wavelength
  deserve particular attention. Keep the paper primary in every group.
  Also refine each primary solution once and separately replace the pin
  radius by the rod radius at constant wall-to-pin ratio. Report the effects
  of mesh and feed separately. Retain the balance and algebraic residual.
* Archive every prediction before opening any of the fourteen files.
  Do not adjust the assumed feed, electrical lengths, disk radii or
  reference plane from these data.

## When opening the files

1. Fetch the files by OSF id from `https://osf.io/download/{id}/`. Check
   the hashes. The original folder is `Figure7Data`, now Figure 8 in the
   paper. Disk sizes are **radii**. File lengths are millimetres, disk
   radii centimetres. [The offset file](https://osf.io/download/66750e19993d1500f5049702/)
   with SHA-256 `e364038aeeb5e9f7490cf0378b114d4a73d1c8b4f127c859f46aae0f335f5785`
   lists `1286` in the position corresponding to 1.286. We assign that row
   by position and Table 2. Check for an author correction before use.
2. Interpolate **complex** S₁₁ linearly between adjacent frequency samples.
   The primary measure is the absolute difference of reflection magnitudes
   at the Table 2 frequency. It is unchanged by lossless reference-plane
   translation. Report each row and the median and maximum for each wire
   radius. Compare the two lengths at fixed disk size and the four disks
   at fixed length. Report the filename-frequency effect separately.
3. Also score the complex difference and signed R and X errors in ohms.
   Use Γ = Γfile exp(+4πjfd/c), with signed offset d in metres and velocity
   factor one, as in the earlier study. Also report zero and reversed
   correction. Report all three interpretations regardless of outcome,
   since a matched delay can rotate the complex reflection while leaving its
   magnitude unchanged. No per-row selection of sign.
4. Report even a poor result. If mesh, feed or reference-plane spread is
   comparable with a discrepancy, that observable has weak power to
   distinguish models. Treat each geometry as one test. Samples from the
   same lab and feed design share systematic errors. Keep numerical residuals
   and power defects separate from experimental uncertainty.
