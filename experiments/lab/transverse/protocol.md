# Transverse calculation and independent check

Use the six SI fixtures, conventions, fields and acceptance criteria in
the [comparison protocol](../cross/protocol.md). Freeze the predictions
before reading the independent finite-element values. Keep the first
attempt at 64 harmonics, including any failure. Compare with 128 and 256
on every jacketed case. If a case needs more resolution, try 512. Use the
first passing order for the comparison and retain all later refinements.
Include both slopes on every case.

The calculation uses an analytic two-cylinder air solution and angular
matching of the material contrast. Require the following on each jacketed
case, including an air-filled jacket with a live material derivative.

* The linear residual divided by the largest absolute load is at most
  $2\times10^{-10}$ in maximum norm. Zero load gives the unperturbed
  solution.
* Repeat at $\lfloor2N/3\rfloor$. Check the relative change in complex
  differential capacitance, each annular electric energy integral, and
  $\sum_n n|g_{in}|^2$ on each circle, for normalized incident modes
  $g_{in}$. Require the largest change to be at most $10^{-7}$. A bare
  surface has exactly zero annular energy.
* The sum of both dielectric losses must match the terminal loss to
  $10^{-8}$ relative. Real permittivities give zero loss. Require a
  positive real capacitance and nonnegative attenuation and conductance.

Additional checks cover the unequal-radius bare formula, transparency,
swapping the conductors, scaling, separation and material sensitivities,
and peak-phasor power balance. Compare forward and reverse derivatives
with central perturbations of both metal and jacket radii, spacing, real
permittivities, dielectric loss and frequency. The unit tests also
exercise small gaps that require more harmonics.

The guards concern the transverse problem at one frequency. With an
inhomogeneous cross section use $k_0 D\max(1,\sqrt{|e_1|},\sqrt{|e_2|})
\leq 0.3$ as a conservative scope limit for quasi-TEM propagation. The
numerical tests do not bound dispersion or radiation on a finite line.
