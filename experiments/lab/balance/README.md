# Why the jacket costs almost 80 MHz

Start with one prediction for the 203.2 mm wire. The current has its
maximum at the feed and falls like a cosine to zero at the tips. Inside
the plastic, approximate the electric field as radial. These choices
give **78.04 MHz** of downward shift. The [full field calculation](../delta/)
gives **78.66 MHz**.

| Prediction | Bare | Flush jacket | Drop |
|---|---:|---:|---:|
| One cosine, thin-wire expression | 704.86 MHz | 626.82 MHz | 78.04 MHz |
| Same cosine, exact cylindrical distance | 705.15 MHz | 627.14 MHz | 78.01 MHz |
| Antsolve, finite jacket | 702.13 MHz | 623.47 MHz | 78.66 MHz |

The calculation starts with lengths and permittivity. No frequency or
measured ordinate enters as a parameter. Keeping more digits in the
table makes the subtraction reproducible.

## A charge argument

Current stops at each end. Wherever it changes along the wire, charge
has to accumulate and disperse every cycle. At fixed charge the electric
displacement just outside a long round wire is proportional to $1/r$.
The electric field is that displacement divided by permittivity. Put
plastic in an annulus. It reduces the voltage associated with the charge
by a fraction $1-1/\epsilon_r$ of the old voltage across the annulus.

For a core radius $a$ and jacket radius $b$ the radial integral gives

$$
T=(1-1/\epsilon_r)\log(b/a)=1.00064.
$$

Here $a=0.315$ mm, $b=1.850$ mm and $\epsilon_r=2.3$. The cancellation
between electric and magnetic contributions to reactance now occurs at a
lower frequency. Near 627 MHz the bare-wire terms for the trial current
sum to about $-111$ Ω. The plastic contributes $+111$ Ω.

Charge in this estimate follows the *derivative* of the trial current.
It is largest at the tips. The radial integral is largest per millimetre
next to the metal. This gives two distinct ways of weakening the loading.

| Change to a flush jacket | Estimate of upward shift | Full calculation |
|---|---:|---:|
| Remove 4 mm at each tip | 6.44 MHz | 9.37 MHz |
| Leave a 50 µm air layer against the metal | 6.82 MHz | 7.10 MHz |
| Expose 2 mm across the feed | less than 0.01 MHz | −0.15 MHz |

The estimate misses the sign of the small feed change. It also
underestimates the effect of the ends. The field near the feed and the
charge concentration at the rims differ from this smooth trial. On the
flush dipole it gives 54.06 Ω resistance at resonance versus 58.79 Ω
in Antsolve. A useful estimate for the shift can be a poor match for the
complete admittance.

## Reproduce it

[estimate.py](estimate.py) needs only Python's standard library.
[finite.py](finite.py) uses NumPy and SciPy to check the distance
approximation. The [derivation](derivation.md) supplies the integrals,
normalization and an independent radiation check.

```sh
python -S -m experiments.lab.balance.estimate
python -m experiments.lab.balance.finite
```

The radial approximation applies here to one smooth trial. Extending
it to arbitrary fine charge patterns can give [negative electric
energy](../../physics/jacket/README.md#two-ways-to-get-negative-electric-energy).
It has no role in the installed dipole solver.
