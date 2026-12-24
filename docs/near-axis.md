# Near fields on a wire or its extended axis

Antsolve integrates ordinary wire fields from the solved current and charge, including the two endpoint charges of each interval. This avoids subtracting large, nearly equal fields at short wire ends. A [comparison at 5,808 exterior points](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-fields-from-the-feed-to-the-tip) checks this against direct integration of the electric dyad and its magnetic counterpart. Explicit `EK` and `KH` controls retain their own electric projection rules. Both solvers use the radius convention below.

**Use on-wire values for compatibility checks.** NEC-2 does not resolve fields in a conductor. The reported field can change sharply across a historical cutoff. On the nine-segment dipole in the [controls](../tests/test_near_axis.py), the axial electric magnitude changes from 414.53 V/m to 5.9349 × 10⁶ V/m as the point moves from 5 to 6 μm past the tip.

For each point the native `NEFLD` and direct `NHFLD` routines scan segments in order. The first segment of length `L` and radius `a` satisfying both tests supplies the observation radius `AX = a`.

* The axial distance from the segment center is at most `0.5001 L`.
* The squared perpendicular distance is at most `0.9 a²`.

Otherwise `AX = 0`. Every wire contribution at this point, including images, uses `RH = sqrt(perpendicular_distance² + AX²)`. The numerator of the transverse direction stays unchanged. Reversing two unequal-radius wires at a joint can therefore change the field. Beyond the wire, `RH ≤ 10⁻¹⁰` wavelengths suppresses the radial electric and azimuthal magnetic terms. The axial electric term remains. The [Sommerfeld-ground convention](ground.md#near-fields) still depends on the input profile.

At a bend the extended kernel can divide by zero at a non-extended end when the point lies exactly on that wire’s extended axis. Both native programs returned `NaN` on the electric control. The backend raises `Unsupported` there and handles the finite direct magnetic request separately.

Beyond an image wire’s end, its magnetic contribution vanishes on its axis. Antsolve retains the direct field there. The historical `HSFLD` routine zeroes both contributions from that segment. Use `--compat` to reproduce that result.

## Compatibility verification

The reconstructed [January 1981 source](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/printed/README.md) selects `AX` in `nec.f` lines 5498–5512 and 6009–6023. The [NEC2DX source](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/fortran/README.md) uses `nec2dx.f` lines 6065–6079 and 6627–6641. The projection rules are in `EFLD`, `EKSC`, `EKSCX` and `HSFLD`.

The 12 paired controls matched all 3,475 printed fields in each profile. A separate diagnostic replay of the already assessed public model `xnec2c-99b961411714ef11` used the saved reference listings. Each profile passed the unchanged comparison over 21 frequencies, 4,725 electric points and 14,763 pattern samples. This replay leaves the original assessment unchanged.

```sh
python -m unittest tests.test_near_axis tests.test_kernels tests.test_ground_kernel
```
