# Release notes

## Unreleased

* The [antenna validation report](docs/Antsolve-antenna-accuracy.pdf) ships with the source archive. The [measurement guide](docs/accuracy.md), [numerical checks](docs/validation.md) and [NEC-2 comparisons](docs/qualification.md) cover the evidence for each solver.

* The [examples](examples/README.md) include free and fixed-column versions of the half-wave dipole. The [test and build guide](docs/release.md) covers local checks and the optional NEC-2 release replay. The [study records](https://github.com/physicsrob/antsolve/tree/273dcf189e8dda3618f0545bea91e3cd5b7d3844) remain in Git history.

* Antenna decks based on published designs now carry their source and a link in the opening `CM` cards. Free and fixed-column versions include the same credit.

* Antsolve uses the [Apache License 2.0](LICENSE). Both packages include [NOTICE](NOTICE). The source archive adds [citation metadata](CITATION.cff) for researchers.

## 0.1.0rc3

**NEC-Neo is now Antsolve.** The package, command and Python module are all named `antsolve`. Install from a checkout with `python -m pip install .`. The rename leaves both solvers’ equations unchanged.

| Earlier development builds | Antsolve |
| --- | --- |
| Distribution `nec-neo` | Distribution `antsolve` |
| `import necneo` | `import antsolve` |
| `necneo.Modern()` | `antsolve.DefaultSolver()` or call `antsolve.simulate(deck)` directly |
| `nec-neo --solver modern` | `antsolve` or `antsolve --solver default` |
| `run.solver == "modern"` | `run.solver == "default"` |

Use `NEC2()` or `--compat` for NEC-2 compatibility as before. Antsolve still reads [saved systems](docs/cli.md#reuse-a-saved-system) from the earlier package when their numerical version matches. New Antsolve checkpoints use the new header. Native NEC-2 saves keep their original format.

### Changes in this release

* [Build a ladder-fed doublet](docs/insulated-doublet.md) from the arm tips, two feeder wires and bend radii. Set the drive span independently of wire spacing. Use `legs()` to identify both sides when measuring current.
* [Subdivide a round wire locally](docs/insulated-doublet.md#refine-the-wire-beside-the-wall) with `subdivide_tube`. Change the resolution near a wall or bend while keeping all port voltages, radii and existing cuts fixed.
* [Check power independently](docs/diagnostics.md) from a complete deck pattern or a live wire, axial or surface solution. `antsolve.diagnostics` also checks reciprocity, passivity, symmetry and changes under refinement.
* Compare [common and differential currents](docs/accuracy.md#current-on-parallel-rods) with published probe readings. Both components use the complex currents at matching heights.
* Compare [resonance predicted from dimensions](docs/accuracy.md#resonance-from-dimensions) with the response at a known frequency. The two tests use the same twelve monopoles on a finite square sheet.

* [Closed round loops](docs/assemblies.md#close-a-loop-of-round-wire) carry current through the closing ring. [Partial sleeves](docs/insulation.md#insulation-on-a-routed-tube) leave bare metal or an air layer inside a jacket. Full bonded coverings admit a larger electrical radius within the [tested material range](docs/insulated-doublet.md).
* [Stepped and branched tubes](docs/tube-junctions.md) and [rods bonded to plates or boxes](docs/bond.md) share a conducting mesh across the join. Resolve the drive on the rod separately from the current through the joint.
* [Coax-fed monopoles](docs/coaxial-feed.md) support a physical pin, an optional sleeve, a conducting disk or infinite plane and an explicit coaxial reference plane.
* [Materials in contact](docs/material-interfaces.md) include rectangular solids split into slabs and laterally infinite ground layers. The finite block moves as one object with individually differentiable permittivities. The ground stack uses fixed material properties.
* [Two-wire feeder measurements](docs/feeder-site.md#read-the-currents-on-both-wires) give signed conductor currents, spatial RMS and the fitted incident and reflected currents at a chosen plane.
* The [measurement comparison](docs/accuracy.md) now includes the insulated square loop, a loop around two touching dielectrics, a tank wall and conductors bonded to finite screens.
* [An insulated doublet over soil](docs/insulated-doublet.md) combines a continuous round wire, both legs of its feeder and a detached dielectric wall. `DefaultSolver.solve_surfaces` and prepared systems accept a thin `Jacket` on each round conductor. Differentiate outer radius and permittivity, inspect `jacket_losses` per conductor and use `dissipated_power()` for heat in the entire assembly excluding soil.
* [Two insulated wires](docs/line-parameters.md) can have different diameters, jacket thicknesses and materials. `DefaultSolver.line_parameters` computes differential propagation, impedance and dielectric heating per metre for a straight uniform pair in air.
* [Refinement checks](docs/assemblies.md#compare-the-quantity-you-care-about) compare named quantities over successive resolutions. `SurfaceSolution.pec_residual` measures tangential electric field on eligible stretches of round perfect conductors.
* Antsolve enforces a [static magnetic field identity](docs/assemblies.md#check-the-dielectric-response) on closed dielectric surfaces. This corrects a wrong sign in the predicted material response of a low-frequency test wall.
* [The coated dipole](docs/coated-dipole.md) traces a 79 MHz shift to the field inside the jacket and compares the prediction with 40 readings from the original authors' figures.
* [Release checks](docs/release.md) compare metadata and file contents, normalize permissions and verify the wheel against the digest recorded by the compatibility run.

* [Insulated dipoles](docs/insulation.md) support a finite jacket touching the metal and a physical source across an air gap. `DefaultSolver.solve_dipole` uses rotational symmetry, resolves the jacket ends and differentiates the response to changes in permittivity and drive voltage.
* [Elevated assemblies](docs/feeder-site.md) can use a perfect ground plane or homogeneous soil. `power_split()` separates sky radiation from ground transmission, including power carried by fields that decay in air. `box` represents finite rectangular dielectrics with independent mesh counts along each axis.

* [Antsolve's surface solver](docs/assemblies.md) couples round wires with smooth bends, open metal sheets and separate [dielectric objects](docs/dielectrics.md) in free space. Drive several ports in one factorization, measure heat in each body and differentiate position, voltage or permittivity. Finite conductivity on round wires uses a skin-effect approximation. The optional kernels require a C++17 compiler on Linux or macOS. Existing deck, wire and compatibility calls are unchanged.

* Antsolve rejects overlapping wire spans before assembly. It reports unconnected taps and crossings with their location, warns about slightly tilted close wires and handles turns at 45° consistently under translation.
* [`air_power`](docs/design.md#check-the-numerical-result-separately) checks a passive antenna over soil for excess upward radiation. Antsolve now warns automatically on [simple voltage drives](docs/diagnostics.md#low-wires-over-soil). It keeps the selected ground model.
* Antsolve uses [paired radius samples](docs/ground.md#default-wire-reactions) to remove a spurious slope when a Sommerfeld wire is reversed. Regenerate version 4 `GN 2` wire saves without an explicit `KH` using `WG`. These systems now use version 5. Both NEC-2 formats are unchanged.
* [Deck limits](docs/cli.md#limit-the-size-of-a-job) now include 1,000,000 scheduled actions by default across the entire file. Use `max_actions` to adjust the limit. Antsolve also accepts `max_matrix_bytes` and warns by default when a main dense matrix exceeds 2.25 GiB.

## 0.1.0rc2

**The integrated wire solver became the default in rc2.** The same deck or geometry can give a different impedance, current distribution and pattern after this upgrade. Use `--compat`, `antsolve.compat.simulate` or `antsolve.compat.solve` with the original cuts to reproduce a historical NEC-2 run. The input dialect and report layout are still separate choices.

* `DefaultSolver()` and `NEC2()` share the [same interface](docs/solver-interface.md). `Galerkin()` and `--solver galerkin` remain aliases for the default solver. The reported solver name is `default`. The integration preview argument is gone.
* Import the historical voltage-driven tensor plan from `antsolve.compat.wire_plan`. The original `antsolve.wire_plan` entry point is deprecated.
* Regenerate Galerkin preview saves with `WG`. Antsolve writes version 4 checkpoints. Use `--compat` or `antsolve.compat.read_green` for native NEC-2 and refined NEC-2 version 1 saves.
* Antsolve resolves open ends and sharp turns automatically. Its wire solver retains the analytical boundary terms, corrects the local potential for round conductors and preserves the radiating part of tiny wire interactions. [Validation and limits](docs/validation.md#beyond-nec-2)
* Antsolve integrates [elevated wire interactions over soil](docs/ground.md#default-wire-reactions) with a plane-wave expansion for `GN 2`. The design API accepts `ground_model="sommerfeld"` with `Soil` at fixed frequencies. The historical wire calculation remains available in compatibility mode.
* Antsolve projects ordinary [wire near fields](docs/numerics.md#near-fields-on-a-wire-or-its-extended-axis) from current and charge, including the two ends of every wire interval. On the extended axis of a reflected wire, only the image contribution to the magnetic field vanishes. Compatibility mode preserves the historical result.
* [Large wire grids](docs/solver-interface.md#how-the-default-solver-integrates-the-field) can use block assembly to reduce peak memory. The final solve remains dense.
* `antsolve.AccuracyWarning` identifies close parallel wires, surfaces that fail a closure check, wires attached to surface patches and unused trailing `FR` cards. `antsolve.design.diagnostics.box_flux` measures local power in free space.
* The [14-element Yagi](docs/yagi.md) now optimizes 26 dimensions with Antsolve. The original [cutting-tolerance study](docs/tolerances.md) selects NEC-2 explicitly.

## 0.1.0rc1

These earlier notes describe the defaults and solver status in rc1.

This is the first release candidate to put **both solvers in one installable backend**. It runs on the CPU with NumPy and PyTorch. The [14-element Yagi](docs/yagi.md) shows how to optimize 26 dimensions in PyTorch and check the result against Fortran NEC-2. [Compare gradients with a derivative-free search](docs/yagi.md#what-gradients-bought-us) on the same design. The [worked examples](docs/worked-examples.md) cover the quarter-wave vertical and the dipole over soil.

### What you can do

* Run an existing deck with `antsolve`, `python -m antsolve` or `antsolve.simulate`. The historical calculation and free-field dialect are the defaults. Use `--dialect fixed-bz` for January 1981 fixed columns.
* Compare methods using `NEC2()` and `Galerkin()` from `antsolve`. Both provide `simulate`, `execute`, `read_green` and `solve`. Select the second method at the command line with `--solver galerkin`. [Solver guide](docs/solver-interface.md)
* Build wire designs with shared endpoints and a physical voltage span. `antsolve.design.solve` now accepts series components, perfect ground and internal subdivision just like `NEC2().solve`. Differentiate impedance, fields and gain on a fixed mesh. [Design guide](docs/design.md)
* Test the sensitivity of impedance and gain to separate changes in wire and feed cuts with `antsolve.design.optimize_mesh`. Inspect `study.met` and the unresolved measurements before using the mesh for a search. [Mesh guide](docs/meshing.md)
* Run the [examples](examples/README.md), including a routed two-wire feed, a loaded dipole and a phased array restart.
* Use SWR gradients to choose two tighter cuts or [optimize a Yagi for cutting and drilling errors](docs/tolerances.md). Compare both approaches on the same 256 simulated builds.

### Upgrading a development checkout

Import methods from `antsolve` and physical components from `antsolve.design`. The experiment modules remain in the research checkout for replay. They are unnecessary in application code. The installed package now includes the numerical implementation that those studies use.

Historical NEC-2 remains the default. A native NEC-2 Green's function file still needs the original wire cuts. For refined or Galerkin jobs, read the file with the method and subdivision used to create it. **Regenerate version 1 Galerkin files with `WG`.** Version 2 records the changes to reciprocal quadrature and saved operators. Historical NEC-2 files and version 1 refined NEC-2 files are unchanged. A saved finite-ground monopole can reopen its grounded end on either method, with checks on new ground contacts preserved.

The [command line](docs/cli.md) retries short writes. If reporting to a pipe fails, the runner reports failure and removes the side files it just published when they still point to its staging files. A receiver might already have read part of a failed stream.

### Limits

The deck interpreter covers a [documented subset](docs/cards.md) of NEC-2. The differentiable API covers wire layouts with one source. Galerkin is experimental. Compare predictions on other meshes and, where possible, with measurements. The [validation guide](docs/validation.md) separates historical agreement, feature coverage and physical prediction. The independent 99% compatibility objective remains open.
