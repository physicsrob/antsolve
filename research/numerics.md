# What the wire equations require

The useful factorization is into **basis construction, bare segment fields, linear algebra and observations**. It separates topology from electrodynamics and permits direct comparisons with intermediate results from another engine. The reference descriptions are [NEC-2 Part I](https://nec2.org/other/nec2prt1.pdf) and [the modeling guidance in Part III](https://nec2.org/part_3/secii.html). The executable version is [wire.py](../experiments/tensor/wire.py). [Provenance and limitations](sources.md) matter for any product derived from this work.

## Variables and dimensions

Use a positive-time phasor convention with outgoing factor `exp(-i k R)`. The prototype takes metres, wire radii in metres, frequency in MHz in a `Model` and radians in the field evaluator. The `geometry` override takes frequency in Hz. The conversion point should move into the type system for production.

For N segments, P source voltages and D field directions, the geometry consists of center and unit tangent arrays of shape (N,3), lengths and radii of shape (N), and a sparse list of endpoint connections. One leading batch dimension works for the demonstrated sweeps. The solve uses complex128. After computing wavelength λ the solver works in wavelengths, so k = 2π. Measured and code-derived values used for parity are

```text
λ = 299795637.69272923 / f_Hz
η = 4π × 10⁻⁷ × 299795637.69272923
kernel prefactor = 4.771341189 i
series-load ω = 1.883698955 × 10⁹ / λ
```

They are implementation conventions. Deriving every constant from one more precise speed of light changes the answers. Preserve the constants with the numerical profile and record that profile with every result.

### The unknowns

Let s be signed distance from center along segment j, in wavelengths. The coefficient vector x has one entry per wire segment in this study. A, B, C are dimensionless, sparse, real N × N maps. Every column gives the physical pieces that participate in one basis function. The three current components in amperes and the continuous reconstruction are

```text
a = λ A x        b = λ B x        c = λ C x
I_j(s) = a_j + b_j sin(2πs) + c_j cos(2πs)
I_center = a + c
```

An ordinary interior basis touches three segments. A junction has a variable number of neighbors. Each stored link includes both endpoint signs. A conductor ending on a perfect ground plane can contribute a reflected link to its own column. Open ends have a radius-dependent correction. The tensor code pads the connection lists to a common width. The compiled implementation should group by valence and retain sparse support for exceptional junctions.

### Basis construction in compact form

For segment p set `d = π length`, `s = sin d`, `c = cos d`, `u = π radius` and `β = 1 / (−log u − 0.577215664)`. At either endpoint sum `β_j tan(d_j) / β_p` over its attached segments j. At an open endpoint substitute `u(1 − u²/2) / (1 − u²)`. Write those left and right quantities as L and R. For the central piece, with unindexed quantities belonging to p,

```text
D  = sin(2d)(1 − LR) + cos(2d)(L + R)
hL = (2s² + R sin(2d)) / D
hR = (2s² + L sin(2d)) / D
A_pp = −1
B_pp = (hL − hR)/(2c)
C_pp = (hL + hR)/(2s)
```

For endpoint sign e on p and sign t on j, use hL or hR at the corresponding end. The neighbor entries are `A_jp = −e t h β_j / (β_p sin(2d_j))`, `B_jp = t A_jp sin(d_j)` and `C_jp = −A_jp cos(d_j)`. For a reflected self-link the sine term uses e. Accumulate contributions with coincident indices. This formula passed the published and generic cases here. Guard small denominators and degenerate wires before extending it to unrestricted input. The probe records the sparse coefficients directly, so a sign mistake can be localized before a solve.

### Testing and assembly

K₀, Kₛ and K꜀ give the tangential electric field at observation segment i from each of the three components on source segment j. Their units follow from wavelength normalization. A series impedance ZL contributes at the center. A vector V of impressed segment voltages is zero away from sources.

```text
M = K₀ A + Kₛ B + K꜀ C − diag(ZL / length) (A + C)
q_i = −V_i / (λ length_i)
M x = q
```

`length` here is in wavelengths. The source acts on the physical length in metres. The load row is generally spread over several coefficient columns. Altering one load changes one row and permits a rank-one update. There is no reason to invert M explicitly.

The dimensionless asymmetry `‖M−Mᵀ‖F / ‖M‖F` on [half.npz](../benchmarks/results/half.npz) is 0.0604. A reciprocal two-port can still pass a port reciprocity test. With a real selector S of shape N × P, `Yport = Sᵀ λ(A+C) solve(M, −diag(1/(λ length)) S)` maps ideal port voltages to currents. The driving-point quantity V/I depends on other excitations and terminations. It is not generally the corresponding open-circuit diagonal of Zport.

### When a network shares the feed

The [NumPy terminal solver](../experiments/tensor/terminals.py) and its [PyTorch counterpart](../experiments/tensor/responses.py) each build the response to one unit voltage at each selected segment using one multi-column solve. Let Ya map terminal voltages to the corresponding wire currents. Add a nodal network admittance Yn, and let D denote driven terminals, F the others. Kirchhoff’s current law on the undriven terminals gives

```text
Y = Ya + Yn
Y_FF V_F = −Y_FD V_D
I_source = (Y V)_D
P_input = 0.5 Re(V_Dᴴ I_source)
P_wires = 0.5 Re(Vᴴ Ya V)
P_circuit = 0.5 Re(Vᴴ Yn V)
```

An [NT card](https://nec2.org/part_3/cards/nt.html) contributes a symmetric two-terminal-pair admittance block specified in siemens. For a [lossless line](https://www.nec2.org/part_3/cards/tl.html) with electrical length t, the two diagonals are `−i cot(t) / |Z₀|` plus the shunt admittances. The off-diagonal is `i / (Z₀ sin(t))` with the sign of Z₀ encoding the crossed-line option. A zero specified length in these fixtures requests the straight-line distance between segment centers. The prototype rejects near-zero sine and poorly conditioned floating blocks. An alternative constraint formulation is needed at half-wave multiples.

This matters for the [12-element log-periodic example](../benchmarks/networks/free/manual5.nec). Its 1 V drive draws 23.625 mA in magnitude, while the first wire carries 2.935 mA at the feed. The source impedance is about 42.326 − j0.447 Ω. The 11.812 mW of input power splits into 10.761 mW for the antenna and 1.050 mW in the terminating conductance. Normalizing gain to the wire current at the drive would misrepresent the system.

The [six test problems](../benchmarks/results/networks.csv) also include two ordinary dipoles with a straight or crossed line, a line with shunt admittances and a passive NT network in free space and above soil. Both serializations were read through the [specialized decoder](../experiments/reference/networks.py). Against PyNEC the worst relative port error was 1.34e−10, current error 4.66e−11, complex field error 8.77e−11 and gain error outside deep nulls 4.71e−9 dB. [Timing the same operator under changing terminations](performance.md) shows when it is worth preparing the terminal columns.

## Integration

For source half-length h, axial offset z and perpendicular distance ρ including the observation radius, the essential scalar integral is

```text
G = ∫ from −h−z to h−z of exp(−i k R) / R dx
R = sqrt(x² + ρ²)
```

Integration by parts gives endpoint terms. For sine and cosine pieces the remaining second derivative cancels the k² term. For the constant piece it leaves G. The code computes the three projections together, avoiding three separately formed vector fields. Self, near and far terms require different attention.

| Rule in [quadrature.py](../experiments/tensor/quadrature.py) | Computation | Largest relative error in G |
| --- | --- | --- |
| Raw 6-point | Unmodified integrand, one interval | 0.711 |
| Legacy | Self-term extraction, variable steps, 3/5-point Romberg comparisons at a local 1e−4 threshold | 8.88e−5 |
| Fixed 6-point | Integrate 1/R analytically, use expm1 for the rest, split at the closest point if internal | 4.10e−6 |
| Moment 6-point | Integrate 1/R − k²R/2 + k⁴R³/24 analytically, integrate the remainder on one interval | 2.71e−10 |

The [160 interactions](../benchmarks/results/integrals.csv) span lengths 0.002–0.15λ, ρ/length from 1e−4 to 0.5, and offsets from center through five lengths. The [independent calculation](../experiments/tensor/integrals.py) uses `x = ρ sinh t` to cancel the denominator and integrate the real and imaginary parts by adaptive SciPy quadrature. These are sampled errors, with no uniform bound. The extra moment subtractions involve cancellation at large R. Limit their domain or switch to ordinary smooth quadrature before using this method generally.

The [end-to-end measurements](measurements.md) tell a different story. All 59 eligible models fail the 1e−6 significant-entry target with either six-point rule. Eight fail the 1e−5 current target, despite all passing the 1e−4 port and 0.01 dB gain tests. More nodes leave this difference nearly unchanged. The reference's adaptive decisions matter. Keep its rule in the compatibility profile.

### Other kernels and limits

- `KH` uses a distance in wavelengths at which the source is approximated by its moment at the segment center. The measured default is 1.0. The [boundary experiment](gradients.md) and [compression experiment](performance.md) make its effects visible.
- `EK` uses second-order finite-radius corrections with special treatment of bends. Tested here on equal-radius straight wires and squares only. The prototype sets bend masks when constructing the plan. Do not deform a wire across a mask boundary using that plan.
- The `LD 0` path covers series RLC with tag-local ranges. `LD 5` covers the high skin-effect parameter approximation used by the copper case. Other regimes and load combinations require separate tests.
- A perfect plane uses an image with reversed horizontal current and preserved vertical current. `GN 0` applies separate TE and TM reflection coefficients. `GN 2` is excluded from the parity implementation. A [separate spectral experiment](ground.md) checks finite ground with a different numerical formulation.

## Observations

The far-field transform integrates each piece analytically. For direction r̂, source tangent u and w = r̂·u, define `S(t) = sinc(t) = sin(πt)/(πt)`. For normalized length l and center p, the contribution before transverse projection is

```text
l exp(i k r̂·p) u [a S(lw) + (c − i b) S(l(w+1))/2 + (c + i b) S(l(w−1))/2]
```

Include any reflected contribution, then project the sum onto θ̂ and φ̂ with factor −iη/2. The output is the complex far-field coefficient rE with common propagation phase suppressed. Power and total power gain follow from

```text
Pin = 0.5 Re Σ V_i I_i*
G = 2π (|rEθ|² + |rEφ|²) / (η Pin)
```

A nonpositive Pin makes this gain normalization unsuitable. Preserve the underlying phasors, flag the normalization and keep legacy floor values in the writer. A comparison of gains alone cannot detect a phase or polarization error.

### Near fields and charge

For the same current coefficients, charge conservation in the positive-time convention gives center line charge `i b/(f_Hz λ)` in C/m. The [near-field implementation](../experiments/tensor/near.py) takes Cartesian coordinates in metres. It evaluates E from the endpoint expressions and the remaining constant-current scalar integral, using the actual distance to the axis at an off-axis probe. H follows by taking the curl of the magnetic vector potential. The integration uses the coordinate transformation `s − z = ρ sinh t` and a 48-point Gauss rule, with a 96-point refinement check. E is returned in V/m and H in A/m.

On the loaded manual dipole, the 15 probes run along the surface of the wire. Eight other free-space examples contribute 48 sites each. The [399 positions per field](../benchmarks/results/near.csv) agree with the PyNEC NE and NH API to a worst per-case relative norm of 8.11e−11 for E with the historical integral and 4.97e−6 for H. Doubling the transformed quadrature order changes either transformed estimate by less than 6e−14. The H discrepancy persists. These tests cover ordinary wire fields off-axis at or beyond the wire radius. They exclude on-axis and interior points, ground, patches and the extended kernel. The [two-execution example](compatibility.md) provides independent printed anchors for charge and E.

## What was verified

The [reference snapshots](../benchmarks/results/reference.csv) capture the matrix before factorization, right-hand side before the backsolve, solution before the current transform, geometry and sparse basis. On the 64 models the largest relative residual `‖Mx−q‖₂/‖q‖₂` is below 7e−13 and the largest relative discrepancy in reconstructed center currents is below 1.4e−13. The [comparison harness](../experiments/tensor/compare.py) obtains no electromagnetic quantities from snapshots during its forward calculation. It uses the archived angular grid dimensions for sampling.

| Quantity | Worst observed across NumPy and Torch, legacy rule |
| --- | --- |
| Basis maps, relative norm | 9.37e−13 |
| Full matrix, relative Frobenius norm | 2.56e−10 |
| Largest significant entrywise relative difference | 1.47e−9 |
| Excitation, relative norm | 1.43e−15 |
| Expansion coefficients, relative norm | 3.51e−10 |
| Physical currents, relative norm | 3.45e−10 |
| Port impedances, relative norm | 3.43e−10 |
| Largest port difference | 5.19e−8 Ω |
| Total input power, relative | 3.54e−10 |
| Both complex field components together, relative norm | 3.12e−10 |
| Gain outside deep nulls | 2.50e−8 dB |

Significant entries exceed 1e−6 times the largest matrix magnitude. Gain samples must be more than −60 dB relative to the reference peak. Norms include the other entries and the complex field nulls. See [parity.csv](../benchmarks/results/parity.csv) and [large.csv](../benchmarks/results/large.csv).

After the primary implementation, a [deterministic challenge](../experiments/reference/challenge.py) drew 16 configurations in each of 12 families, seed 20261216, with no rerolls. Frequencies are log-uniform between 7 and 500 MHz. The families include a tilted dipole, stepped radius, horizontal wire over a perfect plane, sloped wire over simple soil, loaded off-center dipole, Yagi, loop, inverted V, driven pair, T-loaded vertical, thick EK wire and close parallel pair. All [192 NumPy results](../benchmarks/results/challenge.csv) passed the same four criteria. Worst significant matrix entry, current norm and port norm differences were 3.35e−10, 2.35e−10 and 2.35e−10 respectively. Worst gain error was 1.88e−7 dB. This comparison uses unrounded generated parameters. It adds input diversity within known families and uses the same reference engine. A [second pass in PyTorch](pytorch.md) selected the compiled operator on 112 of these cases and the ordinary tensor expression on 80. All 192 passed.

Physical checks are separate. [Current reversal, scaling, translation, superposition and reciprocity](../benchmarks/results/invariants.csv) are all within 1.2e−8 on their selected tests. Short center-fed dipoles approach the triangular-current estimates `Rrad ≈ 20π²(L/λ)²` and `D ≈ 1.5` within 1% here. The [angular](../benchmarks/results/angular.csv) and [mesh](../benchmarks/results/mesh.csv) studies also retain counterexamples. A shallow junction can have an excellent algebraic residual and very poor energy balance. [NBS measurements](../benchmarks/nbs/README.md) illustrate uncertainty in the physical reconstruction.
