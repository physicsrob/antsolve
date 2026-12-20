# Does the cube change reception the way it changes transmission?

This is a follow-up to the [impedance and power study](README.md). The
numerical targets below are specific to this comparison. Agreement between
two projected models would leave their common conductor physics untested.

Keep the dipole, plate, drive, frequency and nominal cube position. Set
$\epsilon_r=2-0.2j$. Observe the complex transmitted far field along
$\hat n=(2,-1,2)/3$ in two linear polarizations,

$$
p=(-4,2,5)/(3\sqrt{5}),\quad q=(1,2,0)/\sqrt{5}.
$$

The straight line current contributes exactly zero to $q$. This makes
the weaker polarization a useful check on the other two objects.
Use the same reference phase at the feed center in both directions.

1. Transmit at 1 V peak. Find $F=\lim_{r\to\infty}r e^{jkr}E$ in each
   polarization. Receive from the same direction with a 1 V/m plane
   wave, setting the source voltage to zero. Require the complex port
   current multiplied by $-jk\eta/(4\pi)$ to agree with $F$ to 0.01%
   for each polarization. Integrate the field from the outgoing currents
   separately from the incoming plane-wave test.
2. Take differences from the metal-only antenna. Excluding the cube
   from the outgoing field while keeping its influence on the metal
   must cause a visible error in at least one polarization, above 5%
   of the cube-induced change. Also test the sensitivity of $F$ to real
   relative permittivity, holding loss fixed. Compare the two-solution
   derivative with a centered perturbation on smaller meshes to 0.01%.
3. Compare the boundary and volume predictions for the two complex
   changes and their two derivatives on the same 50-coefficient wire
   and 16 × 16 sheet. Use 16 and 24 volume cells across the cube and
   4 and 6 boundary cells across each face. For each of the four
   quantities aim for less than 2% relative discrepancy using the fine
   volume value as denominator. If the sum of absolute last-step
   changes exceeds 2% on the same scale, call the comparison unresolved.
   Preserve the initial results if another refinement is needed.
