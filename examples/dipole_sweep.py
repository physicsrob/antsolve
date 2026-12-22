"""How do feed match, local electric field and broadside gain vary across a band?"""

import numpy as np

from antsolve import DefaultSolver, NEC2, parse_program

DECK = """CE Half-metre vertical dipole in free space, one volt peak
GW 1 21 0 0 -0.25 0 0 0.25 0.001
GE
FR 0 3 0 0 280 20
EX 0 1 11 0 1
NE 0 1 1 1 0.10 0 0
RP 0 1 1 1000 90 0
EN
"""


def main():
    # Parse once. Each solver gets the same three frequencies and observation points.
    program = parse_program(DECK)
    print("Solver     MHz    R (ohm)    X (ohm)   50-ohm SWR    |E| (V/m)   Gain (dBi)")
    for solver in (NEC2(), DefaultSolver()):
        for result in solver.execute(program):
            z = result.impedances[0]
            reflection = abs((z - 50) / (z + 50))
            swr = (1 + reflection) / (1 - reflection)

            # NE samples Ex, Ey, Ez 10 cm from the feed. RP looks along +x.
            near, far = result.observations
            field = np.linalg.norm(near.values[0])
            gain = far.pattern.total_db[0]
            print(
                f"{solver.name:9} {result.frequency_mhz:4.0f}"
                f" {z.real:10.2f} {z.imag:+10.2f} {swr:12.2f} {field:12.3f} {gain:12.2f}"
            )


if __name__ == "__main__":
    main()
