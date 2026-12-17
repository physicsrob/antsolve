# Coastal ground reference study

**The second assessment retains one failed program and both failed profiles for
`fresh-9d773292e6918f6e`.** In a separate [development study](../compatibility/acceptance/evidence/phase3/native/coastal.json), the January 1981
and NEC2DX solvers each matched all 2,330 printed numeric fields of the original
candidate listing. Both reported 14.8472 + j105.451 Ω at the feed, 105 segment
currents and 0.654619 mW input power at the feed. Both solvers exited zero with
empty stderr and no nonfinite values. The unchanged comparison also passed the
behavior, layout and file checks.

## Why the assessment stopped

The two pinned SOMNEC generators exited zero and wrote complete binary grids.
Each GNU Fortran process reported `IEEE_UNDERFLOW_FLAG IEEE_DENORMAL` on stderr.
The [frozen capture rule](../compatibility/acceptance/qualification.md#isolated-capture)
requires a clean generator run, so neither NEC executable had been launched.
There was no step-size or convergence diagnostic. In the archived `somnec2d.for`,
lines 57–58 refer to the optional text dump. Lines 162–165 write `SOM2D.NEC`
even with printing off.

The recorded generator inputs specify relative permittivity 81, conductivity
5 S/m and 1.83 MHz. Both retained grids pass the original framing, dimension,
finite-value and medium checks. Their 2,150 binary64 values match byte for byte,
including the complex relative permittivity 81 − j49114.77595628415. The full
records differ in integer widths. This agreement establishes compatibility on
the retained grids. It cannot establish the physical accuracy of the ground
model or justify ignoring floating-point diagnostics in general.

## Reproduce separately

The [diagnostic](../compatibility/diagnostics/coastal_reference.py) verifies the
original run, settings, input, candidate listing, grid and solver hashes before
launching either solver. It uses fresh copies of the grids, the original process
limits and one native solve per profile. Neither the generators nor the candidate
run again. The output directory must be new and outside the assessment archive.

```sh
python -m unittest tests.test_coastal_reference
python -m compatibility.diagnostics.coastal_reference \
  --archive .build/phase3-fresh-qualification/run \
  --build-root .build --output .build/phase3-coastal-study
```

The study retains raw process files and both native listings. Its `study.json`
records the generator notice, solver status, stderr, any nonfinite lines and
full comparison results. The recorded SHA-256 of this summary is
`ff12110e58c1d5ba55184978f341e71dc5682293d623bdbfd4012e438772b0ae`.
