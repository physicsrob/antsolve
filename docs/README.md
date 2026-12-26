# Antsolve documentation

[Install Antsolve](../README.md#install-and-run-the-optimizer) · [Examples and NEC files](../examples/README.md) · [How the solver works](how-it-works.md)

## How well do the predictions match measurements?

- [Antenna validation report](antenna-validation.md) compares NEC-2, OpenNEC and Antsolve against 19 published experiments. The [PDF](Antsolve-antenna-accuracy.pdf) is formatted for printing.
- [Accuracy and limitations](accuracy.md) summarizes the results by antenna type and discusses where the choice of model matters.

## Run an existing NEC-2 model

- [Run a deck from the command line](cli.md) or [load it in Python](backend.md)
- [Read a report](worked-examples.md#read-a-nec-2-report-and-its-numerical-results) and [choose a solver](solver-interface.md)
- [Supported cards](cards.md) and [compatibility results](qualification.md)

## Design and optimize an antenna

- [Describe an antenna in Python](design.md) and [choose a mesh](meshing.md)
- [Model a quarter-wave vertical or a dipole over soil](worked-examples.md)
- [Add series loads and conductor loss](series-loads.md)
- [Optimize a 70 cm Yagi](yagi.md) and [see which dimensions matter most](tolerances.md)

## Model the installation

- [A feed line beside a pipe and a beam on a mast](installations.md)
- [Optimize a Yagi with its supports in place](installed-yagi.md)
- [Common-mode current and ground loss on a ladder-fed doublet](feeder-site.md)
- [A doublet with insulated ladder line](insulated-doublet.md)
- [A whip, a finite roof and two coax routes](roof-coax.md)
- [Model nearby conductors and materials in 3D](assemblies.md)

## Feeds, joints and insulation

- [A coax-fed monopole on a screen](coaxial-feed.md)
- [A rod on a plate or box](bond.md)
- [Stepped tubes and branched conductors](tube-junctions.md)
- [Insulation and a physical feed gap](insulation.md)
- [Why 4 mm of insulation matters at the tip](coated-dipole.md)
- [Two insulated wires as a line](line-parameters.md)

## Dielectric materials

- [Place a dielectric block beside a dipole](dielectrics.md)
- [Model two materials in contact](material-interfaces.md)

## Check a numerical result

- [Power balance, mesh sensitivity and reciprocity](diagnostics.md)
- [Numerical validation](validation.md) and [checks for an optimized design](validation.md#can-i-trust-an-optimized-design)
- [Units, field conventions and derivatives](numerics.md)

## NEC-2 card and report details

- [Wire geometry, arcs, helices, connections](wire-geometry.md)
- [Surface patches](surfaces.md)
- [Voltage sources and impedance reports](excitation-fields.md)
- [Plane waves and receiving patterns](incident-reports.md)
- [Networks and transmission lines](networks.md)
- [Wire fields over ground](ground.md)
- [Sommerfeld ground tables](somnec.md)
- [Radial screens and two-media ground](terrain.md)
- [Gain and power normalization](normalized-reports.md)
- [Coupling with `CP`](coupling.md)
- [Plot files](plots.md)
- [Numerical Green files and restarts](ngf.md)

## Project reference

[Architecture](../ARCHITECTURE.md) · [Package overview](package.md) · [Build and check a release](release.md) · [Release notes](../CHANGELOG.md)
