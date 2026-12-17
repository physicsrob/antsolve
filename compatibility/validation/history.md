# Which NEC differences matter to validation?

The comparison below uses publications and the supplied *NEC-5 Validation Manual*. It does not infer version behavior from PyNEC. Record the executable, revision, precision, input grammar, physical constants, ground data and output conventions for each run. Two programs that accept the same wire coordinates can excite different electrical problems.

## NEC-2

The ordinary wire formulation uses an electric field integral equation (EFIE), a three-term sinusoidal current representation and point matching. Conducting surfaces use a magnetic field integral equation (MFIE) for closed bodies. The standard thin-wire kernel locates current on the axis and tests on the surface. The optional extended kernel (EK) has geometric restrictions, including fallback to the ordinary approximation at bends. The applied-field source (EX 0) is on a segment. A current-slope-discontinuity source (EX 5) sits at its first end, with a simple junction and matching collinear neighbors. See the [NEC-2 modeling guidelines](https://www.nec2.org/part_3/secii.html), [EX card](https://www.nec2.org/part_3/cards/ex.html) and [Burke's NEC-4 theory manual, §1 and §4](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf).

[Part III, §VI](https://www.nec2.org/part_3/secvi.html) identifies additions including the numerical Green's function, the Sommerfeld–Norton ground option and tapered wire input. A radius taper can be legal input and still give poor impedance. Record native output, including the historical ground table dependency, before any interpretation of physical accuracy. A deck containing a radial-screen approximation describes a different problem from one containing buried conducting wires.

## NEC-3

The major extension was a Sommerfeld formulation for buried wires and wires crossing the air–ground interface. Crossing the interface changes the conditions on charge and requires interactions between media. The history in [Burke's theory manual, printed pp. 1–3](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=11) also reports support for a homogeneous dielectric or lossy infinite medium.

Burke distinguishes standard NEC-3 from research variants, including an insulated-wire version, a specialized radial-screen solver and work on electrically small antennas. Keep the specific variant with any claimed result. See [*Present Capabilities and New Developments in Antenna Modeling with the Numerical Electromagnetics Code NEC*, UCRL-98107](https://digital.library.unt.edu/ark%3A/67531/metadc1060994/m2/1/high_res_d/5088865.pdf) and [*The Future of NEC-Like Models*](https://www.osti.gov/servlets/purl/5437013).

## NEC-4 and 4.1

[Burke's January 1992 theory manual](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf), especially pp. 3 and 21, describes a surface current distribution on the tube with axial testing, end treatments, stepped-radius and junction changes, and measures against loss of precision at low frequency. The old EK approximation is absent in that treatment. Insulation became part of the standard code. Wire EFIE and closed-surface MFIE remain. The specialized electrically small loop treatment was separate.

[Burke's 2003 note on 4.1](https://aces-society.org/includes/downloadpaper.php?nf=dca3f1a86f4562e02a674f98a08590aa&of=60) describes fixed array limits, in-program generation and reuse of ground tables, altered geometry commands and line sampling of E and H. These statements describe the 4.1 distribution compared with older NEC. They do not establish that each feature first appeared at 4.1. In particular, a request for a new ground frequency can imply different auxiliary files in NEC-2 and 4.1.

## NEC-4.2

[Burke, LLNL-TR-490316 (2011)](https://www.osti.gov/servlets/purl/1117909) documents both the retained GN 2 and the new GN 3. The latter uses adaptive sampling for cubic interpolation, can separate branch contributions, evaluates E and H directly, and revises far-distance approximations. The report illustrates sensitive near-H fields over seawater. It also documents a current source (EX 6) and dynamic array allocation.

An unqualified label such as “NEC-4 ground” leaves a material ambiguity. Record the GN option, soil convention and precise table provenance. Preserve the NEC-2 interpretation of each card under the legacy profile.

## NEC-5

Burke, LLNL-SM-791163, §§1, 2.1, 2.2, 3 and 4 (printed pp. 1–13, 30–32 and 41, PDF pp. 3–15, 32–34 and 43), describes a mixed-potential EFIE for wires and surfaces. It approximates line integrals with centroid potentials. Linear wire basis functions and triangular or rooftop surface functions replace the earlier combination. A dedicated junction function links surface and wire current. Patch edges must coincide. The wire potential uses a singular static term and an approximate phase-dependent remainder. Its “extended” kernel means something different from NEC-2 EK.

The ordinary drive moves to a segment end or patch edge. A centered dipole typically uses an odd number of segments in NEC-2 or 4 and an even number in 5. Splitting a source across two sites changes its effective width. Preserve attachment position, orientation, total voltage, current definition and the effective gap when comparing. Above ground, NEC-5 interpolates potentials. NEC-4 interpolates fields. Burke's conclusion on p. 48, PDF 50, cautions that the sinusoidal representation in NEC-4 can converge more quickly near dipole resonance.

[LLNL describes a later, separately distributed command-line update](https://softwarelicensing.llnl.gov/product/nec-v50) covering current-source gain, MININEC-type ground fields, ground-file suppression and network or line issues. Keep the 2019 manual's original engine distinct from updated binaries. No later executable is required to run the tests in this directory.

## What to preserve in today's evidence

- Original cards and job order, requested and realized source locations, segment direction, attachment rule and port normalization.
- Wavelength constants, geometry after connections, segment lengths and radii, surface connectivity, material and ground settings, and solver-specific files.
- Accepted power, loss terms, complex currents, polarization and gain convention, requested and observed grids, and all warnings. A gain figure without its denominator cannot establish energy balance.
- Independent evidence type for each comparison. A primary measurement, a plot transcribed twice, an analytic limiting case and another NEC implementation warrant separate conclusions.
