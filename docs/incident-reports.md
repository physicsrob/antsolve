# Checking NEC-2 plane-wave reports

The [independent acceptance reader](../compatibility/surface_reports.py) accepts listings that have a plane-wave excitation and no voltage feed. The default wire and network readers retain their feed requirement. The [incident checks](../compatibility/incident_reports.py) use only echoed controls, the printed geometry and the observed tables. They import no candidate parser, writer or solver.

## What a solution contains

Each 107-column excitation record yields one `incident` row. Its five fields are θ, φ and η in degrees, the EX polarization code, and the dimensionless axial ratio. LINEAR, RIGHT and LEFT correspond to 1, 2 and 3. The reader verifies their spelling, field precision and agreement with the echoed EX card to half a printed increment.

The reader expects a current row per wire segment and a [surface current row](surfaces.md) per patch. A new incident angle gets new currents. A second observation of the same single angle can reuse the currents. For example, the first Delaware deck prints an NE grid, then a separate RP grid under the next card number.

The RP sweep runs through frequencies, then incident φ, then incident θ. For each solution, the independent RP observation grid varies θ fastest. For NE and NH the Cartesian grid varies X fastest. The reader checks both row counts and observation coordinates. Missing, duplicate or reordered tables, a missing frequency or a truncated listing fail the read.

The tested profile uses one explicit FR card per job. Multi-frequency runs use a single ordinary RP trigger. Near-field requests and later trigger reuse require a single frequency and one incident angle. Free space, perfect ground and ordinary finite ground are covered. An active XQ solve, Sommerfeld ground, combined feed and incident drives in one job, and selected current output remain outside this reader profile.

## Evidence

The [reader tests](../tests/test_incident_reports.py) use short listing excerpts to test parsing and malformed inputs offline. The optional replay checks these counts separately for each of the January 1981 and NEC2DX builds.

| Public input | Incidences | Wire currents | Patch currents | NE rows | RP rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| [udel-patch01](../compatibility/models/free/udel-patch01.nec) | 1 | 0 | 54 | 81 | 703 |
| [udel-patch02](../compatibility/models/free/udel-patch02.nec) | 3 | 0 | 24 | 0 | 2,109 |
| [udel-patch03](../compatibility/models/free/udel-patch03.nec) | 1 | 0 | 17 | 0 | 703 |
| [guide07-08](../compatibility/models/free/guide07-08.nec) | 6 | 118 | 0 | 0 | 44 |

Run `python -m unittest tests.test_incident_reports`. Set `NECNEO_STUDY` to the recovered study directory to include the eight native listings and the negative checks that remove a final current row.

Two small wire probes checked the remaining formats on both native builds. A seven-segment, 0.4 m dipole with `FR 0 2 0 0 200 10`, `EX 3 2 2 0 10 30 20 5 10 .5` and `RP 0 1 1 0 30` yielded eight solutions. A single-angle EX 3 probe at 149.9 MHz triggered NH followed by NE and RP, all sharing one set of currents. These checks establish listing structure. The acceptance comparison measures numerical agreement separately.
