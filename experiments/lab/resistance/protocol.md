# Can ordinary material loss account for the two admittance curves?

Keep the [existing graph readings](../fixture/README.md), the nominal
203.2 mm length, 0.315 mm metal radius, 1.85 mm outer radius and the
2 mm continuous voltage span. The insulation ends flush. Work in air,
use the solver's 299.8 Mm/s and one volt peak. Compare both the open
tube and a solid rod with a conducting disk at each outer tip. Use the
same voltage span throughout. This is a defined feed assumption.

## Fixed material choices

* Use real relative permittivity 2.3 as a control. Separately add
  constant loss tangent 0.0003 or a passive relaxation near 1 GHz
  with loss tangent 0.0002 there. Compare the latter against a solid
  polymer grade envelope with static permittivities 2.26 and 2.325
  and tangent 0.0003 at 1 GHz. Treat grade variation separately from
  dispersion. See the [material references](materials.md).
* Compare a perfect conductor with a 58 MS/m round copper wire using
  a surface impedance. Also double the entire copper impedance as
  a stress case. For copper over steel use a cladding thickness of
  6% of radius, and 3% as a separate thin-layer test. Quantify how
  sensitive the result can be to the underlying material. The outer
  metal diameter stays fixed. No specimen parameters are inferred.
* Include copper and the nominal dispersive material together. Keep
  all results. Do not optimize any material or geometry parameter.

## Tests

1. Match the open perfect conductor against the
   [previous calculation](../delta/README.md) and independently check
   a finer mesh. Compare the complex reaction integral of the PEC
   current with direct solves including the boundary impedance. Check
   power independently by outgoing flux plus heat in both materials.
   Also test a two-layer cylindrical impedance against radial numerical
   integration.
2. Sweep $x=L/\lambda$ from 0.36 to 0.51 in steps of 0.01. Use
   [the same interpolation and graph boxes](../delta/protocol.md)
   for all cases. Include both G and B at the separate marker
   abscissas. Keep the Miller and Burke and Jiao readings separate.
3. Compare the first descending B zero, G there, both shoulders and
   signed residuals. Test numerical resolution of crossing shifts and
   changes in G and B using fresh near-resonance calculations. Target
   0.05 mS on the absolute response and 0.01 mS on conductor changes.
   Resolve smaller contributions separately from any graph-reading
   or fixture uncertainty.

## Checks selected after the sweeps

The first sweep suggested shifts of just a few kilohertz for ordinary
dielectric loss. At each predicted crossing evaluate the field on the
finer grid, convert the small remaining B to an equivalent frequency
change with the local interpolated slope, and compare those changes
against the solid PEC control. Check the combined case directly at
Jiao's $B$ reading near 0.429 and $G$ reading near 0.448. Also impose
the entire 0.006 real-permittivity drop from the NPL broad-band example
at $x=0.422578$ on perfect metal. This last case deliberately exaggerates
dispersion across the narrow sweep. Leave the original cases unchanged.
