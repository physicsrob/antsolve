# Test inputs and reference values

Run `make test-backend` from the repository root for a first check. The
[build guide](../../docs/release.md) lists the other suites. The data here
work offline. To add a regression, keep the smallest input that shows the
problem, record the source of its expected result and check a specific
observable. Include the designer and source in the opening `CM` cards of
any deck based on a published design.

## NEC-2 compatibility

* [expected.csv](expected.csv) records frequency, feed and radiation
  results printed by NEC2DX for twelve small programs. [free](free/) and
  [fixed](fixed/) exercise both input formats. The half-wave dipole is
  shared with the [examples](../../examples/README.md). A sweep stays
  together so its request order and frequency changes are tested.
* [public](public/), [printed](printed/) and [guide](guide/) contain
  attributed examples from Burke and Poggio's NEC-2 User's Guide, the
  University of Delaware collection and the FUNET archive. The notes on
  [card coverage](../../docs/cards.md) describe the larger historical set.
* [networks](networks/) contains two-port cases in both dialects.
  [expected.csv](networks/expected.csv) preserves the order and complex
  values of ports reported by the January 1981 Fortran program across
  changes of drive, network and frequency.
* [dipole.ngf](dipole.ngf) is a native NEC2DX saved system. The
  [restart test](../test_green_jobs.py) checks the file and the listing
  after reuse. [ground](ground/) holds SOMNEC tables from the reconstructed
  1981 program (`.21`) and NEC2DX (`.som`). They encode dimensions with
  different integer widths. The [grid tests](../test_somnec.py) compare
  the complex fields at every grid point.

## Physics and numerical checks

* [NBS measurements](nbs/measurements.csv) include six Yagis at 400 MHz
  and the calculated results relative to a folded dipole. The `NBS_`
  columns come from Viezbicke, [Technical Note 688](https://doi.org/10.6028/NBS.TN.688).
  The [comparison](../test_nbs_solvers.py) runs both solvers.
* The [center](free/monopole-center.nec) and [corner](free/monopole-corner.nec)
  feeds reproduce a [monopole on a conducting cube](https://doi.org/10.1109/TAP.1987.1144172).
  The approximate admittances at 1060 MHz were read from the measured
  curves in Burke's NEC-5 Validation Manual, figures 3.1.3 and 3.1.4.
  The [test](../test_solver_default.py) also halves the wire segment
  length while holding the driven span at 7.5 mm.
* [reference.csv](integrals/reference.csv) and [pair_reference.csv](integrals/pair_reference.csv)
  describe independent spectral solutions for open cylinders. The
  [SciPy checks](../check_galerkin_references.py) regenerate the reference
  calculations. [cylinders.csv](integrals/cylinders.csv) selects converged
  values for 24 configurations. The solver tests check impedance, complex
  fields, radiated power and changes with mesh refinement.
* [entries.csv](integrals/entries.csv) gives the nine basis interactions
  and twelve derivatives of each for [eleven wire pairs](integrals/line-inputs.json).
  The [independent calculations](../reference/wire/) include direct
  integration of the field and integration by parts with endpoint terms.
* [ports.csv](integrals/ports.csv) preserves the independent impedance
  and reactance derivatives for 17 [wire geometries](../reference/wire/models.py).
  Each row names the dimension being varied and its unit. Both integration
  methods are tested on the same meshes.
* [port-regressions.csv](integrals/port-regressions.csv),
  [scattering.csv](integrals/scattering.csv) and [installed.json](guide/installed.json)
  preserve earlier calculations. They detect changes to solver output and
  documented examples. Physical checks also compare incident, scattered
  and absorbed power, and exchange the drive and observation ports.

The [original studies](https://github.com/physicsrob/antsolve/tree/273dcf189e8dda3618f0545bea91e3cd5b7d3844)
record the inputs, extraction methods and larger sweeps. Paths in test
comments that refer to a study are relative to that revision. For comparisons
with measured antennas, see the [accuracy report](../../docs/accuracy.md).
