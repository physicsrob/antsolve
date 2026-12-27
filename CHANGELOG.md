# Release notes

## 0.5.2

The default solver automatically speeds up values and first derivatives for
eligible large Sommerfeld jobs with fixed soil. The first such job in a
process waits for Numba compilation. Small jobs, higher derivatives and
`torch.func` still use PyTorch.

This release corrects two slopes over Sommerfeld ground, where Antsolve
averages the field at two points on opposite sides of a wire. The slope no
longer jumps when those points trade places, and it follows their quick
rotation where a wire nearly lines up with its image.

Large Python wire models check for unintended contact faster. `--compat` is
unchanged.

## 0.5.1

The default solver now assembles Sommerfeld ground interactions faster.
This applies to NEC-2 files that select the Sommerfeld ground with `GN 2`
and to Python calls that pass `ground_model="sommerfeld"`. When you move
an antenna near fixed wires, the solver can skip recalculating the ground
interactions between those wires during differentiation. Their currents
still respond to the moving antenna.

## 0.5.0

This is the first release on PyPI. Install Antsolve with
`python -m pip install antsolve` and run an existing NEC-2 file with
`antsolve myantenna.nec`. The [Python and Yagi examples](README.md#install-and-run-the-optimizer)
now run without a Git checkout. NEC-2 compatibility mode is unchanged.

### Power, insulation and installation

* For a round wire with a dielectric jacket clear of perfect ground,
  the surface solver now includes image charges when computing the
  jacket’s effect on feed current and loss. This correction does not
  apply over lossy or layered ground.
* [Power checks](docs/diagnostics.md) now sample more directions by
  default for electrically large wires and free-space assemblies.
  This reduces apparent power errors from missed lobes. Set `orders`
  explicitly to keep the same grids when comparing derivatives.
* For surface assemblies over ground, `PowerBalance.heat_orders` reports
  the integration orders for dielectric heat when they differ from
  those used for the fields.
* Surface calculations no longer require a C++17 compiler. Pip installs
  Numba with Antsolve, and Numba compiles the Python integration routines
  for the CPU on first use.

### Wires, metal surfaces and dielectrics

* The default Python `solve` accepts a mesh that marks named wires as
  round surfaces with `mesh_for(..., round_orders=...)` and lossy solids
  through `dielectrics=`. Wires, round conductors and dielectric solids
  are solved together. Other wires keep the sinusoidal wire model.
* This new case needs free space, one fixed frequency and bodies that do
  not touch. Other requests raise an error. Calls without these options
  run the wire calculation as before.
* Dielectric heat now counts in the power balance. `absorbed_power_w()`
  reports it, and radiated plus absorbed power should match the
  accepted power.
* `prepare_surfaces` and `solve_surfaces` accept `modes=` when the first
  body is one continuous round tube. It sets the highest angular order
  for each path section.
* [Trim a Yagi beside its boom and mast](examples/trim_installed.py)
  with gradients on wire rods, then check the cuts with every conductor
  round. Its predictions are sampled in free space.
* `optimize_mesh` and `compile_mesh` accept wire meshes only. Refine
  round surfaces with explicit counts.

## 0.4.0rc1

This candidate brings three installation studies to the Python surface
solver. The NEC-2 deck interface and compatibility mode are unchanged.

* [Compare two feedline routes and two mast positions](docs/installations.md).
  Keep the source and endpoints fixed, measure both line currents in the
  same direction and check a separate mast against a welded tee.
* [Choose rod lengths with a mast present](docs/installed-yagi.md).
  Check the match and realized gains across frequencies, cutting errors
  and mesh changes. Use PyTorch to differentiate a mast translation.
* [Model the outside of a coax shield](docs/roof-coax.md).
  Couple a finite metal body, whip and source case to a lossless
  transmission line and a specified choke impedance. The guide compares
  the numerical solution with Bempp-cl. The fixture has no measured
  vehicle reference.

The surface integrator now resolves a tube end facing the side of another
tube when their bounding volumes overlap but the end plane proves a gap.
The quadrature limits and contact checks are unchanged.

## 0.1.0

Run a [NEC-2 deck](docs/cli.md) or build a [wire antenna in Python](docs/design.md).
Both use the integrated wire solver by default. Use `--compat` or
`antsolve.NEC2()` on the original cuts to reproduce the historical calculation.
The [solver guide](docs/solver-interface.md) covers the differences.

### Saved calculations

* An `LD` card after `GF` must select added wire segments. Antsolve now reports
  an empty selection at the offending card. To change a load on an original
  segment, update the calculation that writes the save.
* Overlapping loads on a wire beside metal patches now keep their warning
  and their combined impedance when the job is saved.
* The default solver applies `max_matrix_bytes` to the extra matrices used
  to join saved wires. A job that previously exceeded the limit silently
  can now stop with the required size.
* The 1981 report layout can render a restart with no added unknowns even
  when the original factor exceeds that layout’s storage limit.
* When matching an Antsolve checkpoint to its `WG` action, Antsolve checks
  the effective `KH` cutoff. The [native NEC-2 file](docs/ngf.md) format
  does not store this setting. Both file formats are unchanged.

### Distribution

The source archive includes the [27-page antenna validation report](docs/Antsolve-antenna-accuracy.pdf),
[examples](examples/README.md) and [installation guide](README.md#install-and-run-the-optimizer).
The [measurement guide](docs/accuracy.md), [numerical checks](docs/validation.md)
and [NEC-2 comparisons](docs/qualification.md) explain how to interpret the results.
The [build guide](docs/release.md) covers the current tests and the optional
historical replay. The [original studies](https://github.com/physicsrob/antsolve/tree/273dcf189e8dda3618f0545bea91e3cd5b7d3844)
remain in Git history.

Both packages include the [Apache License 2.0](LICENSE) and [NOTICE](NOTICE).
The source archive adds [citation metadata](CITATION.cff). Decks based on
published designs credit their sources in the opening `CM` cards.

## 0.1.0rc3

**NEC-Neo became Antsolve.** The rename preserved the equations.
Install with `python -m pip install .` from the source directory.

| Earlier development builds | Antsolve |
| --- | --- |
| Distribution `nec-neo` | Distribution `antsolve` |
| `import necneo` | `import antsolve` |
| `necneo.Modern()` | `antsolve.DefaultSolver()` or `antsolve.simulate(deck)` |
| `nec-neo --solver modern` | `antsolve` or `antsolve --solver default` |
| `run.solver == "modern"` | `run.solver == "default"` |

Antsolve reads [earlier saves](docs/cli.md#reuse-a-saved-system) when their
numerical version matches. Regenerate version 4 default-solver saves of
wires over `GN 2` ground without an explicit `KH`. Version 5 uses
[paired radius samples](docs/ground.md#default-wire-reactions) to remove
a spurious dependence on wire orientation.

* New Python calculations covered [conductors and dielectric bodies](docs/assemblies.md),
  [insulated dipoles](docs/insulation.md), [coax-fed monopoles](docs/coaxial-feed.md)
  and [uniform two-wire lines](docs/line-parameters.md).
* Enforcing a [static magnetic field identity](docs/assemblies.md#check-the-dielectric-response)
  corrected the sign of the material response of a low-frequency test wall.
* Antsolve began rejecting overlapping wires, reporting unconnected taps
  and warning about [excess upward radiation](docs/diagnostics.md#low-wires-over-soil).
  [Deck limits](docs/cli.md#limit-the-size-of-a-job) added `max_actions` and
  `max_matrix_bytes`.

## 0.1.0rc2

**The integrated wire solver became the default.** An unchanged antenna
could give a different impedance, current distribution or pattern. The
[wire calculation](docs/how-it-works.md) added treatment of open ends,
sharp turns, finite radius and [elevated wires over soil](docs/ground.md).
Block assembly reduced peak memory while retaining a dense solve.

* `Galerkin()` and `--solver galerkin` remain aliases for the default solver.
  The integration preview argument was removed.
* Use `antsolve.compat.wire_plan` for the historical tensor plan.
  The original `antsolve.wire_plan` entry point was deprecated.
* Regenerate preview saves with `WG`. The new wire equation used version 4
  checkpoints. The native NEC-2 and version 1 refined NEC-2 formats stayed
  unchanged.

## 0.1.0rc1

The first candidate packaged both wire solvers together. NEC-2 was the
default in this candidate. The Python interface supported [fixed-mesh
gradients](docs/yagi.md) and a separate [mesh study](docs/meshing.md).
Changes to reciprocal quadrature required regeneration of version 1
Galerkin saves.
