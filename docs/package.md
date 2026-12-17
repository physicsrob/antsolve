# NEC-Neo antenna simulation backend

NEC-Neo accepts a subset of NEC-2 wire, surface and mixed antenna programs. It solves in double precision on the CPU with PyTorch and NumPy. This development build returns unrounded results and produces NEC-2 listings.

## Run a dipole

This example uses a 0.5 m centre-fed wire in free space. The frequency is in MHz and the source voltage is 1 V.

```python
from necneo import simulate

run = simulate("""CE Centre-fed dipole
GW 1 21 0 0 -0.25 0 0 0.25 0.001
GE
FR 0 1 0 0 299.792458
EX 0 1 11 0 1 0
RP 0 181 1 1000 0 0 1 0
EN
""")
result, = run.results
impedance, = result.impedances
print(impedance)
```

Expect approximately 84.8163 + j48.0086 Ω. Use `run.listing` for the text report and `run.artifacts` for requested file contents. Both are produced on first access. Python calls leave the filesystem unchanged.

The default dialect uses free fields. For January 1981 fixed columns, pass the exact deck bytes with `dialect="fixed-bz"`. To write a listing from an existing file, use `python -m necneo antenna.nec -o antenna.out` with a new output name.
