# Signed power in NEC-2 reports

NETWK adds each voltage port’s signed contribution, ½ Re(V I*), to the input power. MAIN subtracts network and structure losses to get radiated power, then prints 100 times the ratio of radiated to input power as efficiency. Equal negative powers therefore print 100% efficiency.

RDPAT scales power gain by the reciprocal of input power and directive gain by the reciprocal of radiated power. It averages linear **power** gain even on a directive grid. DB10 prints −999.99 dB for every linear gain below 10⁻²⁰, including negative values. The complex fields remain available. The backend rejects zero and nonfinite input power for voltage sources and zero and nonfinite radiated power for directive gain.

These operations follow [NEC2DX](../compatibility/fortran/README.md) (`dx/nec2dx.f`, lines 6452–6473, 835–837, 7215–7218, 7279–7307 and 2803–2807) and the [1981 reconstruction](../compatibility/printed/README.md) (`nec.f`, lines 5877–5898, 692–694, 6581–6584, 6645–6673 and 2543–2547).

For a driven deck with complete angular coverage, [integrate the stored pattern](diagnostics.md#integrate-a-deck-pattern) with `diagnostics.pattern_power(result)`. This measures outward power independently on either solver.

## Check a passive antenna above soil

The `RADIATED POWER` row is a subtraction. An unphysical far field can
still appear alongside a 100% efficiency. For an unloaded wire with one
source, integrate both far-field polarizations over the upper hemisphere.
The result must lie between zero and the accepted input power. With
passive loads subtract their dissipation from that upper limit.

Antsolve [warns about a resolved excess](galerkin.md#where-to-check-a-result)
on simple wire drives and leaves the historical report columns intact.
The Python [`air_power` diagnostic](design.md#check-the-numerical-result-separately)
works with both solvers. An active circuit or a negative load changes
the power budget.

## Reproducible controls

The [synthetic tests](../tests/test_signed_power.py) use 0.5 m long wires of radius 1 mm in free space. Both pinned programs printed these values.

| Control | Input W | Radiated W | Efficiency |
| --- | ---: | ---: | ---: |
| One seven-segment dipole, −200 Ω at the feed | −3.6878 × 10⁻³ | 2.5999 × 10⁻³ | −70.50% |
| Two wires, 7 and 9 segments | −3.9961 × 10⁻⁸ | −3.9961 × 10⁻⁸ | 100.00% |
| Same pair, 7 and 7 segments | 1.9043 × 10⁻¹⁰ | 1.9043 × 10⁻¹⁰ | 100.00% |

The single wire has an explicit negative resistance. The pair has no loads. The wire axes are 3 mm apart, with `EK` enabled and centered +1 V and −1 V drives at 80 MHz. Changing the second wire’s segmentation reverses the sign of input power. Treat a negative total in this passive example as a reason to investigate discretization before interpreting the gain.

All eight controls passed in each profile, including separate power and directive patterns, signed averages and normalization. Replay the 16 comparisons from a checkout with the pinned builds under `.build`.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ANTSOLVE_NATIVE=.build python -m unittest tests.test_signed_power
```
