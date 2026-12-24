# Checking NEC-2 plane-wave reports

The [independent acceptance reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/surface_reports.py) accepts listings that have a plane-wave excitation and no voltage feed. The default wire and network readers retain their feed requirement. The [incident checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/incident_reports.py) use only echoed controls, the printed geometry and the observed tables. They import no candidate parser, writer or solver.

## What a solution contains

Each 107-column excitation record yields one `incident` row. Its five fields are θ, φ and η in degrees, the EX polarization code, and the dimensionless axial ratio. LINEAR, RIGHT and LEFT correspond to 1, 2 and 3. The reader verifies their spelling, field precision and agreement with the echoed EX card to half a printed increment.

The reader expects a current row per wire segment and a [surface current row](surfaces.md) per patch. A new incident angle gets new currents. A second observation of the same single angle can reuse the currents. For example, the first Delaware deck prints an NE grid, then a separate RP grid under the next card number.

The RP sweep runs through frequencies, then incident φ, then incident θ. For each solution, the independent RP observation grid varies θ fastest. For NE and NH the Cartesian grid varies X fastest. The reader checks both row counts and observation coordinates. Missing, duplicate or reordered tables, a missing frequency or a truncated listing fail the read.

The ordinary incident profile uses one explicit FR card per job. Multi-frequency runs use a single ordinary RP trigger. Near-field requests and later trigger reuse require a single frequency and one incident angle. Free space, perfect ground and ordinary finite ground are covered. A plain XQ can print incident currents without requesting an observation. A subsequent voltage drive can reuse the matrix for an ordinary RP, including a normalized gain table. XQ cuts, Sommerfeld ground and arbitrary switches between excitation types remain outside this reader profile.

## Receiving summaries

With PT 2 the [receiving reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/receiving_reports.py) binds each pair of current and normalized tables to one XQ, a tag-relative wire segment and a single-frequency EX grid of at most 200 incidences. It checks the peak current, normalized magnitudes and dB values, labels, row order and polarization. An operator change can reuse a previous EX or a new EX can replace it. A second explicit EX before execution is ambiguous. Ordinary incident XQ tables before or after a PT 2 sweep must have the expected current rows, including a PT 0 selection if present.

The [control tests](../tests/test_guide_controls.py) cover mixed jobs, replacements after FR and GN, and corrupted angle, polarization, segment and normalization data. The independent reader checks the printed evidence. The backend also declines unsupported combinations before solving.

## Evidence

The [reader tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_incident_reports.py) use short listing excerpts to test parsing and malformed inputs offline. The optional replay checks these counts separately for each of the January 1981 and NEC2DX builds.

| Public input | Incidences | Wire currents | Patch currents | NE rows | RP rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| [udel-patch01](../tests/fixtures/public/udel-patch01.nec) | 1 | 0 | 54 | 81 | 703 |
| [udel-patch02](../tests/fixtures/public/udel-patch02.nec) | 3 | 0 | 24 | 0 | 2,109 |
| [udel-patch03](../tests/fixtures/public/udel-patch03.nec) | 1 | 0 | 17 | 0 | 703 |
| [guide07-08](../tests/fixtures/public/guide07-08.nec) | 6 | 118 | 0 | 0 | 44 |

Run `python -m unittest tests.test_incident tests.test_listing_controls` for the local incident-wave and report checks.

Two small wire probes checked the remaining formats on both native builds. A seven-segment, 0.4 m dipole with `FR 0 2 0 0 200 10`, `EX 3 2 2 0 10 30 20 5 10 .5` and `RP 0 1 1 0 30` yielded eight solutions. A single-angle EX 3 probe at 149.9 MHz triggered NH followed by NE and RP, all sharing one set of currents. These checks establish listing structure. The acceptance comparison measures numerical agreement separately.
