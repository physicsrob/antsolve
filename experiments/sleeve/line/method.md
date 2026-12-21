# How to measure a standing wave with one driven port

## The two lengths

At each height read the net axial current around each metal ring. The
path runs down the left leg and up the right. Average the two readings
with their path signs for differential current. Half their difference
measures common current. Use three Gauss points per panel, weighting
squared errors by length. The two lines have equal weight after dividing
each error integral by that line's integrated squared current.

Fit the two complex current traces in the [specified windows](protocol.md)
to

$$
I_i(z) = A_i e^{-\gamma z} + B_i e^{\gamma z}.
$$

For each trial $\gamma$, solve both linear least-squares problems by QR.
Differentiate the exponential columns, project the derivative of the
fit off those same columns, and take one complex least-squares step in
$\gamma$. Start at $j2\pi f/(3\times10^8)$ per metre. Allow the real
part to move in either direction. Finite radiating ends can give a
nonzero apparent attenuation even on bare metal. Read the speed as
$2\pi f/\operatorname{Im}\gamma$.

In a transverse electromagnetic wave the voltage is
$Z_c(A_i e^{-\gamma z}-B_i e^{\gamma z})$. For a single mode, a
reciprocal launch preserves the bilinear determinant of the two states
even if it is lossy. The two feed voltages are 1 V peak. Thus

$$
V_1 I_{\rm feed,2} - V_2 I_{\rm feed,1}
=2 Z_c (A_1 B_2-A_2 B_1).
$$

This uses the **feed current** through the distributed voltage source
and the **modal amplitudes** fitted inside the line. It needs neither
a known electrical length for the bend nor a reflection phase for
the open rims. Two traces in the same standing-wave state would make
the determinant vanish. The length differences here span roughly a
third to three quarters of a half wavelength. A [synthetic test](test_line.py)
puts a transformer, leakage and series impedance at the launch.

The common launch assumes that interaction between distant ends and
source passes through the fitted mode. Radiation and other modes can
violate this assumption. Varying length and window tests its effect.

## Beyond a transverse mode

For a full Maxwell mode in reciprocal material, reversing propagation
while keeping the same forward-axis metal current reverses the transverse
electric field and retains the transverse magnetic field. The Lorentz
reaction of the two directions is therefore twice the cross-sectional
integral of $E_r H_\phi - E_\phi H_r$, **without complex conjugation**.
Dividing this integral by one core current squared defines the impedance
in the determinant above. It coincides with voltage divided by current
in the TEM limit. Voltage between conductors along an arbitrary path
need not have that property on a dispersive line.

[The supplementary calculation](mode.py) takes the coated differential
propagation constant from [cylindrical matching](../../lab/guided/).
It supplies that constant to a [line-source field solution](../../lab/guided_ref/)
for the same cross section. Integrate the cross product in the two
jackets and the exterior out to 20 decay lengths. The field solution
is unbounded. Only the integral has a radial cutoff.

An independent normalization follows from reciprocity. Hold the two
metal currents at $I,-I$ and change the axial exponent from $\gamma$
to $\gamma+\delta$. Let $F$ be the difference of the required uniform
axial electric fields on the two metals. Pair this forced field with
the backward source-free mode. The derivative along the line of their
integrated reaction is $-\delta$ times the reaction and the outward
flux at the core surfaces adds $I F$. Taking the limit gives
$2 Z_c I = dF/d\gamma$. In the reference code one unit of the first
current means $I=-j2\pi D/(k_0 D\eta_0)$, where $D$ is centre spacing
and $p=\gamma/(j k_0)$. Thus the expression used in [mode.py](mode.py)
is $Z_c=\eta_0 (dF/dp)/(4\pi)$. Use centred steps $10^{-4}$ and
$10^{-5}$ in $p$.

The [two resolutions](modes.csv) use 6 and 12 angular orders for
cylindrical matching, 14 and 20 points per semicircle for collocation,
and 24 and 40 points per quadrature coordinate. The largest relative
boundary mismatch on a separate angular grid fell from
$9.93\times10^{-9}$ to $2.50\times10^{-12}$. The two impedance
calculations differ by $3.65\times10^{-9}$ and $2.96\times10^{-12}$
relative. They share the collocation equations. These are supplementary
numerical checks performed after setting the finite comparison criteria.
