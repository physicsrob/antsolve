# EX 5 on a fixed wire boundary

The tables record the earlier line model. Antsolve resolves free ends and corners without moving the discontinuity source. See the [current tests](../../tests/test_solver_discontinuity.py).

Both methods accept the [historical EX 5 scope](../../docs/discontinuity.md). The source is on one straight wire in free space, at the **first endpoint** of an interior segment. Optional LD 5 conductivity supports the whole wire or a selected range. The [interpreter](../../antsolve/program.py) retains the restrictions on multiple sources, other loading, EK, networks, CP, patches and saved systems.

If original segment 5 begins at the center of an eight-segment dipole, bisecting each segment places the source at the beginning of internal piece 9. The listing still marks segment 5 with a star. For arbitrary cuts the internal index is one plus the sum of child counts before the entered segment. The usual current and charge tables still sample the original centers.

## Prescribed current correction

The [source calculation](../../antsolve/solvers/discontinuity.py) follows QDSRC and TBF in [NEC2DX](../../compatibility/fortran/README.md), beginning at lines 7024 and 8561 of `nec2dx.f`. Temporarily disconnect the first end of the driven piece and suppress its end cap. The temporary function occupies this piece and the next one. Its current vanishes at the feed. It imposes a jump in the derivative there and joins continuously to the forward piece.

For the driven and forward lengths in wavelengths, let *d* and *e* be π times those lengths. The two radii coincide. In the TBF recurrence the radius factors cancel, leaving the following junction coefficient.

```text
q = −(1 − cos(2d)) / (sin(2d) + cos(2d) (1 − cos(2e)) / sin(2e))
```

Using *e* for the forward piece matters when the driven interval is left intact and the next one is split. The [reference implementation](../../antsolve/kernels/discontinuity.py) specializes this relation to two equal lengths.

Let *B* and *C* be the temporary sine and cosine coefficients on the driven piece before scaling. For wire radius *a* and driven length *L* in the same units, multiply the temporary current by

```text
−j 0.01666666667 V / ((ln(L/a) − 1) (B cos(d) + C sin(d))).
```

This gives a correction in amperes. QDSRC uses an additional division by wavelength when applying the historical field column. The line charge just after the source minus the line charge just before it is positive for a positive real voltage on a slender wire, with magnitude 0.01666666667 |*V*| / ((*ln*(*L/a*) − 1) *f* λ).

## Testing the source

Write the total current as *T c + p*. Here *T* maps ordinary expansion coefficients *c* to local current functions and *p* is the prescribed correction. Let *H* map these functions to the voltage drop due to the scattered field and internal impedance.

* **Collocation** evaluates the wire equation at piece centers. The point voltage is between centers. Applying the historical field operator and LD 5 diagonal to the two pieces of *p* with a minus sign supplies the right-hand side.
* **Galerkin** integrates each test function across the source boundary. A voltage *V* concentrated at that point supplies *V* times the conjugate of the test current at the boundary. If *b* is the row of trial-function values there, the equation is

```text
(Tᴴ H T) c = bᴴ V − Tᴴ H p.
```

The [tested field map](../../antsolve/solvers/integrals/assembly.py) exposes the columns before multiplication by *T*. A change of source uses six columns, three per piece, and the [integrated conductor drop](loading.md#distributed-rlc-and-conductor-loss). It reuses the same factorization, including when switching between EX 0 and EX 5.

The scheduler knows which positions a preparation will drive. With no jumps, release the map after assembly. With a few distinct positions, copy only the six columns per position. Keeping a view would retain the entire matrix. A sweep that would copy at least as much storage as the full map keeps it intact. Direct preparations without a declared schedule can also accept any legal jump. [Sweep tests](../../tests/test_solver_discontinuity.py) check the lifetimes across repeated saves and load changes.

Both methods add *p* back before evaluating loss, charge, fields and feed current. With the corrected coefficients *A*, *B*, *C* in amperes, the starred port current is *A* − *B* sin(*d*) + *C* cos(*d*). The negative sine sign evaluates the first endpoint. This current gives the accepted power ½ Re(*V* conj(*I*)).

Omitting the point voltage from the integrated equation is a useful negative control. On the 300 MHz guide dipole it gave 43.8 − j8236 Ω, with radiated power only 0.0067% of endpoint input power. Including the endpoint term gave 78.08 + j45.23 Ω.

## Verification

Run `python -m unittest tests.test_solver_discontinuity` from the checkout. The [tests](../../tests/test_solver_discontinuity.py) include the [guide](../../compatibility/lineage/printed/guide01-04.nec), the inclined wire in both directions, a loaded forward piece and an electrically short wire. They check doubled and tripled subdivisions against explicit decks, changes of source on one factorization, and length, frequency and radius derivatives against finite differences.

The shared collocation path agreed with the pinned listings for all 16 source rows across both historical profiles. For an uneven check, split an eight-segment, 0.5 m vertical wire into child counts (1, 1, 2, 1, 3, 1, 1, 1). Set the radius to 1 mm and drive segment 4 at 250 MHz with 0.7 − j0.25 V. Both native programs were given five consecutive GW spans with 2, 2, 1, 3 and 3 pieces and the source at piece 5. The shared path matched their printed currents of 2.90812 + j3.26284 mA without loading and 2.91628 + j3.25915 mA with 3.72 × 10⁷ S/m conductivity.

An independent integral checks the complete Galerkin equation on a 0.5 m vertical wire with radius 5 mm and conductivity 5 × 10⁵ S/m at 250 MHz. It differentiates the scalar Green function directly and evaluates the axial field one radius off the wire. Each source and receiving piece uses a 128-point Gauss–Legendre rule. Adding the local conductor drop and testing against every trial gives relative voltage residuals below 3 × 10⁻¹¹ on the original seven pieces, doubled cuts and uneven cuts. This check also tests conductor dissipation by direct integration of |*I*|².

For the 300 MHz guide wire, the following ratios use 20-point quadrature in cos θ and 20 points on each piece for conductor loss. Each entry is (integrated far-field power + integrated wire loss) / accepted power. The uneven case uses child counts (1, 1, 1, 2, 1, 3, 1, 1).

| Internal pieces | Collocation, bare | Galerkin, bare | Collocation, LD 5 | Galerkin, LD 5 |
| --- | ---: | ---: | ---: | ---: |
| 8 | 0.966475 | 1.000067 | 0.967631 | 1.000075 |
| 16 | 0.961517 | 1.000000 | 0.961803 | 1.000001 |
| 32 | 0.956933 | 1.000000 | 0.957003 | 1.000000 |
| 11, uneven | 0.920403 | 0.999983 | 0.921762 | 0.999986 |

## Sensitivity to wire orientation

QDSRC uses *L* on the side **after** the boundary. Reversing a wire with unequal lengths on either side changes that normalization. On the seven-interval inclined control, using child counts (1, 2, 1, 3, 1, 1, 1) and reversing the cuts with the wire gave a 21.8% relative complex feed-current difference for collocation and 0.66% for Galerkin. Both methods retain the historical one-sided normalization. For a check of orientation alone, match the two lengths touching the source. With equal lengths there and uneven cuts farther away, the tests recover the same oriented current and the opposite line charge after reversing the geometry.
