# Release notes

## Unreleased

* `Galerkin()` and `--solver galerkin` now use analytical wire boundary terms and pairwise quadrature. This corrects the direction of the reactance gradient for [two closely spaced wires](experiments/integration/README.md). [Numerical checks and timings](experiments/integration/paths.md)
* Remove the preview `integration` argument. Results use `galerkin`. Version 3 saves from the analytical preview remain readable. Regenerate Galerkin versions 1 and 2 with `WG`. [Saved calculations](experiments/solvers/checkpoints.md)
* NEC-2 remains the default. Its two saved formats and historical calculations are unchanged.
* [Galerkin validation](docs/galerkin.md) covers local power, closely spaced wires, stepped tubing, small loops and wire attachments. The solver remains experimental. Be particularly careful with `EK` across a change in wire radius.

## 0.1.0rc1

This is the first release candidate to put **both solvers in one installable backend**. It runs on the CPU with NumPy and PyTorch. The [14-element Yagi](docs/yagi.md) shows how to optimize 26 dimensions in PyTorch and check the result against Fortran NEC-2. [Compare gradients with a derivative-free search](docs/yagi.md#what-gradients-bought-us) on the same design. The [worked examples](docs/worked-examples.md) cover the quarter-wave vertical and the dipole over soil.

### What you can do

* Run an existing deck with `nec-neo`, `python -m necneo` or `necneo.simulate`. The historical calculation and free-field dialect are the defaults. Use `--dialect fixed-bz` for January 1981 fixed columns.
* Compare methods using `NEC2()` and `Galerkin()` from `necneo`. Both provide `simulate`, `execute`, `read_green` and `solve`. Select the second method at the command line with `--solver galerkin`. [Solver guide](docs/solver-interface.md)
* Build wire designs with shared endpoints and a physical voltage span. `necneo.design.solve` now accepts series components, perfect ground and internal subdivision just like `NEC2().solve`. Differentiate impedance, fields and gain on a fixed mesh. [Design guide](docs/design.md)
* Test the sensitivity of impedance and gain to separate changes in wire and feed cuts with `necneo.design.optimize_mesh`. Inspect `study.met` and the unresolved measurements before using the mesh for a search. [Mesh guide](docs/meshing.md)
* Run the [examples](examples/README.md), including a routed two-wire feed, a loaded dipole and a phased array restart.
* Use SWR gradients to choose two tighter cuts or [optimize a Yagi for cutting and drilling errors](docs/tolerances.md). Compare both approaches on the same 256 simulated builds.

### Upgrading a development checkout

Import methods from `necneo` and physical components from `necneo.design`. The experiment modules remain in the research checkout for replay. They are unnecessary in application code. The installed package now includes the numerical implementation that those studies use.

Historical NEC-2 remains the default. A native NEC-2 Green's function file still needs the original wire cuts. For refined or Galerkin jobs, read the file with the method and subdivision used to create it. **Regenerate version 1 Galerkin files with `WG`.** Version 2 records the changes to reciprocal quadrature and saved operators. Historical NEC-2 files and version 1 refined NEC-2 files are unchanged. A saved finite-ground monopole can reopen its grounded end on either method, with checks on new ground contacts preserved.

The [command line](docs/cli.md) retries short writes. If reporting to a pipe fails, the runner reports failure and removes the side files it just published when they still point to its staging files. A receiver might already have read part of a failed stream.

### Limits

The deck interpreter covers a [documented subset](docs/cards.md) of NEC-2. The differentiable API covers wire layouts with one source. Galerkin is experimental. Compare predictions on other meshes and, where possible, with measurements. The [validation guide](docs/validation.md) separates historical agreement, feature coverage and physical prediction. The independent 99% compatibility objective remains open.
