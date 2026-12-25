# Wire units, field conventions and derivatives

Use the [design API](design.md) to vary an antenna. For calculations on
a parsed NEC-2 wire model, `antsolve.compat.wire_plan(program, index=…)`
selects one voltage-driven action and retains its controls. Taking the
raw model from that action can drop circuit and source history. The
[wire kernels](../antsolve/kernels) use float64 geometry, complex128
interactions and a dense PyTorch solve.

## Units and order

| Quantity | Convention |
| --- | --- |
| `Plan(model)` | Metres and MHz. A source selects a one-based segment within a tag. A zero tag selects an absolute segment. `plan.feeds` holds zero-based global indices. |
| `plan.geometry()` | Centres, lengths and radii in wavelengths, direction cosines and wavelength in metres. Both frequency overrides take **Hz**. |
| Matrix | Rows test the field. Each column contributes constant, sine and cosine terms on a segment and its connected neighbours. `model_loads` gives Ω per segment. Assembly divides by normalized length and subtracts the result from the local constant and cosine responses. |
| Voltage drive | −V divided by segment length in metres. The unknowns have units of A/m. Applying the basis and multiplying by wavelength gives coefficients A, B and C in amperes. |
| Centre | Current is A + C. Line charge in C/m is jB/(fλ) with f in Hz and λ in metres. |
| `plan.field` | Directions in radians. Returns complex θ and φ components of rE in volts before propagation to the requested range. |
| [`near.fields`](../antsolve/kernels/near.py) | Cartesian points in metres for one solution. Returns host arrays E in V/m and H in A/m. |

## Fixed-topology input checks

Pass `starts` and `ends` with shape `(..., W, 3)` and `radii` with shape
`(..., W)` to `plan.geometry`. Each of the `W` rows represents one resolved
wire span. Use the same tensor for shared endpoints. In eager mode the
plan checks dimensions, finiteness, positive lengths, radii and frequency,
junctions, ground contacts and `EK` decisions. Pass overrides directly.
In-place edits bypass these checks, and tracing can freeze Python choices.

Resolve the geometry again if contacts change. Derivatives hold the mesh,
connections, kernel choices and integration branches fixed. A derivative
on one side of a `KH` threshold cannot describe crossing it. A `GN 2`
plan uses a [single-frequency grid](ground.md).

### Symmetry and batches

* On `GX` and `GR` copies, NEC-2 copies the loads from one cell. Tie
  corresponding lengths for `LD 2`, `LD 3` and `LD 5`. Tie the radius too
  for `LD 5`. The [plan](../tests/test_plan_domain.py) checks loaded
  dimensions to 10⁻⁹ relative. Two variables can agree in value and
  give different derivatives. For independent changes, expand the cells
  to separate `GW` declarations and reparse.
* Leading axes broadcast. A shared axis pairs entries element by element.
  Use separate axes for a Cartesian product, as in the example below.
  Drives and load overrides take complete segment vectors `(..., plan.n)`
  with zeros at unused entries.
* `plan.field` keeps an observation axis. With `B` frequencies and one
  direction each component has shape `(B, 1)`. Flatten an independent
  angular grid into pairs. For near fields, loop over solutions or use
  `NE` or `NH`.

### Differentiate a dipole at two frequencies

Three lengths and two frequencies give six impedances. Average the
fraction of power reflected into a 50 Ω line over frequency at each
length. Summing these independent objectives gives a derivative for
each length in one backward pass.

```python
import torch
from antsolve import parse_program
from antsolve.compat import wire_plan

deck = """CE Horizontal dipole over lossy ground
GW 1 11 -.25 0 .30 .25 0 .30 .001
GE 1
GN 0 0 0 0 13 .005
EX 0 1 6 0 1
XQ
EN
"""
plan = wire_plan(parse_program(deck))
length = torch.tensor([.46, .48, .50], dtype=torch.float64, requires_grad=True)
axis = plan.starts.new_tensor([1., 0., 0.])
mid = (plan.starts + plan.ends) / 2
offset = length[:, None, None, None] * axis / 2
g = plan.geometry(starts=mid - offset, ends=mid + offset, frequency_hz=[290e6, 300e6])
_, _, _, (a, b, c) = plan.solve(g)
z = plan.voltage[plan.feeds[0]] / (a + c)[..., plan.feeds[0]]
reflected = abs((z - 50) / (z + 50)) ** 2
slope, = torch.autograd.grad(reflected.mean(dim=1).sum(), length)
print(z.shape, slope.tolist())
```

The [central differences](../tests/test_ground_batches.py) from
separately parsed decks check slopes of about −6.08559, +1.67346
and +6.43327 per metre. At 0.46 m, lengthening the dipole slightly
reduces the mean reflected fraction.

## Near fields on a wire or its extended axis

A wire model cannot resolve the field inside a conductor. On the
[nine-segment dipole](../tests/test_near_axis.py), moving from 5 to
6 μm past the tip changes the axial electric magnitude from 414.53 V/m
to 5.9349 × 10⁶ V/m. This jump comes from the observation rule.

Both solvers scan segments in order. The first segment with axial
distance from its centre at most `0.5001 L` and squared perpendicular
distance at most `0.9 a²` sets the observation radius `AX` to its
radius `a`. Otherwise `AX = 0`. Every segment and image then uses
`sqrt(perpendicular_distance² + AX²)` for radial distance without
changing the transverse numerator. Segment order can therefore matter
at a junction.

Beyond the wire, radial distances at or below 10⁻¹⁰ wavelengths suppress
radial E and azimuthal H. Axial E remains. On a bend's extended axis, a
singular `EK` electric request raises `Unsupported`. Beyond an image wire,
Antsolve retains the direct magnetic contribution on the image axis.
`--compat` reproduces the historical cancellation of both contributions.
See [magnetic fields above soil](ground.md#near-fields) and the
[exterior field comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-fields-from-the-feed-to-the-tip).

## Historical choices

The [NEC-2 profile](../antsolve/kernels/profile.py) preserves separate
constants from the Fortran routines.

| Routine | Convention |
| --- | --- |
| MAIN | Wavelength is 299.8 divided by frequency in MHz. Simple soil uses εᵣ − j 59.96 σ λ. |
| SBF, TBF | End caps, connectivity and the small-segment polynomial for 1 − cos(2d) when d ≤ 0.015. |
| INTX, HFK, TEST | Three- and five-point Romberg tests at 10⁻⁴, up to 65,536 subdivisions. INTX removes the diagonal singular term analytically. |
| EKSC, EKSCX, EFLD | Wire field factor j 4.771341189. At and beyond KH the lumped element uses 376.73 Ω. |
| LOAD, ZINT | LD 0–5, including the distributed conventions, the independent reactive constant 1.883698955 × 10⁹ and all three conductivity ranges. |
| FFLD, RDPAT | Radiation multiplier −j 29.97922085 on the integrated segment functions, with π = 3.141592654. Gain uses 376.73 Ω. Angles use the listing's separate degree and radian factors. |

See the [basis and field comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/trace_1981/README.md)
and the [192 wire variants](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/numerics.md#additional-wire-variants)
for unrounded differences.

```sh
python -m unittest tests.test_kernels tests.test_kernel_control tests.test_near_axis
```
